"""Conditional binary-Mk dietary histories for the frozen common cohort.

No data are analysed on import.  --self-test uses synthetic inputs only.
--run fits each fixed dated tree and root prior, then draws stochastic maps
conditional on that fitted rate and the observed binary tip states.  These
histories do not estimate a four-trait evolutionary sequence.  Rate, tree,
measurement, diet-classification and root-prior uncertainty are not integrated.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import platform
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.cluster.hierarchy import cophenet, linkage
from scipy.optimize import minimize_scalar
from scipy.spatial.distance import squareform


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RATE_BOUNDS = (1e-6, 10.0)
MAPS = 999
SEED = 20261206
AGE_BOUNDS_MA = (0.0, 10.0, 25.0, float("inf"))


@dataclass
class Tree:
    n: int
    children: dict[int, tuple[int, int]]
    age: np.ndarray
    root: int
    max_age_error: float


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def make_tree(ages):
    """Reconstruct a pruned ultrametric tree and verify every pairwise age."""
    ages = np.asarray(ages, dtype=float)
    n = len(ages)
    if n < 2 or ages.shape != (n, n):
        raise ValueError("At least two tips and a square age matrix required")
    np.testing.assert_allclose(ages, ages.T, atol=1e-9, rtol=0)
    np.testing.assert_allclose(np.diag(ages), 0, atol=1e-12, rtol=0)
    if not np.isfinite(ages).all() or (ages < 0).any():
        raise ValueError("Nonfinite or negative MRCA ages")
    z = linkage(squareform(2 * ages, checks=True), method="single")
    reconstructed = squareform(cophenet(z)) / 2
    error = float(np.max(np.abs(reconstructed - ages)))
    np.testing.assert_allclose(reconstructed, ages, atol=1e-7, rtol=0)
    age = np.r_[np.zeros(n), z[:, 2] / 2]
    children = {n + i: (int(row[0]), int(row[1])) for i, row in enumerate(z)}
    for parent, kids in children.items():
        if min(age[parent] - age[child] for child in kids) < -1e-9:
            raise ValueError("Negative reconstructed branch length")
    if age[-1] <= 0:
        raise ValueError("Zero tree age")
    return Tree(n, children, age, 2 * n - 2, error)


def transition(rate, duration):
    """Exact symmetric two-state transition matrix, stable for short branches."""
    if rate < 0 or duration < -1e-9:
        raise ValueError("Negative rate or branch duration")
    change = -.5 * np.expm1(-2 * rate * max(0., duration))
    return np.array([[1 - change, change], [change, 1 - change]])


def pruning(tree, states, rate, prior):
    states = np.asarray(states, dtype=int)
    prior = np.asarray(prior, dtype=float)
    if states.shape != (tree.n,) or not np.isin(states, [0, 1]).all():
        raise ValueError("A binary state is required for each tip")
    if prior.shape != (2,) or np.any(prior < 0) or not np.isclose(prior.sum(), 1):
        raise ValueError("Invalid root prior")
    like = np.zeros((2 * tree.n - 1, 2))
    like[np.arange(tree.n), states] = 1
    log_scale = 0.
    matrices = {}
    for node in range(tree.n, tree.root + 1):
        value = np.ones(2)
        for child in tree.children[node]:
            p = transition(rate, tree.age[node] - tree.age[child])
            matrices[(node, child)] = p
            value *= p @ like[child]
        scale = value.max()
        if scale <= 0:
            return -np.inf, like, matrices, np.full(2, np.nan)
        like[node] = value / scale
        log_scale += np.log(scale)
    root_mass = prior * like[tree.root]
    norm = root_mass.sum()
    if norm <= 0:
        return -np.inf, like, matrices, np.full(2, np.nan)
    return float(log_scale + np.log(norm)), like, matrices, root_mass / norm


def fit_rate(tree, states, prior):
    """Grid-assisted bounded MLE with both literal bound values as candidates."""
    lo, hi = np.log(RATE_BOUNDS)
    grid = np.linspace(lo, hi, 241)
    def objective(log_rate):
        return -pruning(tree, states, float(np.exp(log_rate)), prior)[0]
    values = np.array([objective(x) for x in grid])
    best = int(np.argmin(values))
    candidates = [(float(grid[best]), float(values[best])),
                  (float(lo), float(values[0])), (float(hi), float(values[-1]))]
    a, b = grid[max(0, best - 1)], grid[min(len(grid) - 1, best + 1)]
    if a < b:
        result = minimize_scalar(objective, bounds=(a, b), method="bounded",
                                 options={"xatol": 1e-11, "maxiter": 500})
        if not result.success:
            raise RuntimeError("Rate MLE did not converge")
        candidates.append((float(result.x), float(result.fun)))
    log_rate, nll = min(candidates, key=lambda a: (a[1], a[0]))
    rate = float(np.exp(log_rate))
    boundary = "lower" if abs(log_rate-lo) < 1e-7 else "upper" if abs(log_rate-hi) < 1e-7 else "interior"
    return dict(rate=rate, negative_log_likelihood=nll, boundary=boundary,
                lower_bound_nll=float(values[0]), upper_bound_nll=float(values[-1]),
                upper_bound_nll_gap=float(values[-1]-nll),
                grid_best_index=best)


def parity_poisson(lam, parity, rng):
    """Poisson(lam) conditioned on even/odd event count.

    For small lam use the analytically normalized parity series, avoiding
    near-impossible rejection of an odd count. For lam>=4 direct rejection
    has probability at least approximately one half. No tail cutoff is used.
    """
    if lam < 0 or parity not in (0, 1):
        raise ValueError("Invalid parity-Poisson parameters")
    if lam == 0:
        if parity:
            raise ValueError("Opposite endpoints on a zero-length branch")
        return 0
    if lam >= 4:
        while True:
            count = int(rng.poisson(lam))
            if count % 2 == parity:
                return count
    mass = -.5 * np.expm1(-2 * lam) if parity else .5 * (1 + np.exp(-2 * lam))
    count = parity
    probability = np.exp(-lam) * (lam if parity else 1.) / mass
    u = float(rng.random())
    cumulative = float(probability)
    while u > cumulative:
        probability *= lam * lam / ((count+1) * (count+2))
        count += 2
        updated = cumulative + probability
        if updated == cumulative:
            raise FloatingPointError("Conditional Poisson CDF lost a needed tail")
        cumulative = updated
    return count


def sample_map(tree, states, rate, prior, rng, cache=None):
    if cache is None:
        cache = pruning(tree, states, rate, prior)
    ll, likelihood, matrices, root_posterior = cache
    if not np.isfinite(ll):
        raise ValueError("Cannot condition maps on zero-probability tip states")
    node_states = np.zeros(2 * tree.n - 1, dtype=np.int8)
    node_states[tree.root] = int(rng.random() >= root_posterior[0])
    events = []
    stack = [tree.root]
    while stack:
        parent = stack.pop()
        if parent < tree.n:
            continue
        start = int(node_states[parent])
        for child in tree.children[parent]:
            probability = matrices[(parent, child)][start] * likelihood[child]
            probability /= probability.sum()
            end = int(rng.random() >= probability[0])
            node_states[child] = end
            length = max(0., float(tree.age[parent] - tree.age[child]))
            count = parity_poisson(rate * length, start ^ end, rng)
            times = np.sort(rng.uniform(0, length, count))
            state = start
            for number, t in enumerate(times):
                age = float(tree.age[parent] - t)
                events.append((parent, child, number, age, state, 1-state))
                state = 1-state
            if state != end:
                raise AssertionError("Branch endpoints disagree with mapped events")
            stack.append(child)
    np.testing.assert_array_equal(node_states[:tree.n], states)
    return int(node_states[tree.root]), events


def gzip_writer(path):
    """Return deterministic gzip text stream; caller closes it."""
    gz = gzip.GzipFile(filename=str(path), mode="wb", mtime=0)
    return io.TextIOWrapper(gz, encoding="utf-8", newline="")


def finite_quantiles(values):
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    return dict(zip(("q025", "median", "q975"), np.quantile(values, [.025, .5, .975]).tolist())) if len(values) else {"q025": None, "median": None, "q975": None}


def synthetic_checks():
    ages = np.array([[0, 1, 3, 3], [1, 0, 3, 3], [3, 3, 0, 2], [3, 3, 2, 0]], float)
    tree = make_tree(ages)
    q = .17
    tip_states = np.array([0, 1, 1, 1])
    prior = np.array([.3, .7])
    ll, _, _, root_p = pruning(tree, tip_states, q, prior)
    root_masses = np.zeros(2)
    # Independently enumerate every internal state on the small tree.
    for internal in itertools.product((0, 1), repeat=tree.n-1):
        node_state = np.r_[tip_states, internal]
        probability = prior[node_state[tree.root]]
        for parent, children in tree.children.items():
            for child in children:
                e = np.exp(-2*q*(tree.age[parent]-tree.age[child]))
                same = node_state[parent] == node_state[child]
                probability *= .5*(1+e if same else 1-e)
        root_masses[node_state[tree.root]] += probability
    likelihood_error = abs(np.exp(ll)-root_masses.sum())
    posterior_error = np.max(np.abs(root_p-root_masses/root_masses.sum()))
    assert likelihood_error < 1e-14 and posterior_error < 1e-14
    np.testing.assert_allclose(transition(.2, 1.3) @ transition(.2, 2.1), transition(.2, 3.4), atol=1e-15)
    rng = np.random.default_rng(123456789)
    means = []
    for lam in (1e-5, .2, 3.9, 4.1, 25.):
        for parity in (0, 1):
            counts = np.array([parity_poisson(lam, parity, rng) for _ in range(16000)])
            assert (counts % 2 == parity).all()
            expected = lam / np.tanh(lam) if parity else lam * np.tanh(lam)
            se = max(np.std(counts, ddof=1)/np.sqrt(len(counts)), 1e-5)
            assert abs(counts.mean()-expected) < 7*se+5e-5
            means.append(dict(lam=lam, parity=parity, observed=float(counts.mean()), expected=float(expected)))
    roots = []
    for _ in range(5000):
        root_state, events = sample_map(tree, tip_states, q, prior, rng)
        roots.append(root_state)
        assert all(0 <= row[3] <= tree.age[tree.root] for row in events)
    assert abs(np.mean(roots)-root_p[1]) < .03
    return dict(status="PASS_SYNTHETIC_ONLY", likelihood_absolute_error=float(likelihood_error),
                root_posterior_absolute_error=float(posterior_error),
                cophenetic_age_error=tree.max_age_error, parity_poisson=means,
                root_frequency=float(np.mean(roots)), expected_root_probability=float(root_p[1]),
                maps_verified=5000)


def run():
    out = HERE / "outputs"
    out.mkdir(exist_ok=True)
    lock = json.loads((HERE / "inputs/source_lock.json").read_text())
    for item in lock["sources"].values():
        if sha256(ROOT/item["path"]) != item["sha256"]:
            raise ValueError("Pinned source checksum changed: " + item["path"])
    roster = pd.read_csv(HERE / "inputs/species_roster.csv")
    known = roster.loc[roster.det_fruit.notna()].copy().sort_values("species")
    states = known.det_fruit.gt(50).astype(int).to_numpy()
    if len(known) != 36 or states.sum() != 14:
        raise ValueError("Frozen dietary coverage changed")
    ages_path = ROOT / lock["sources"]["ages"]["path"]
    with np.load(ages_path) as archive:
        names = list(archive["names"].astype(str))
        ids = [names.index(s) for s in known.species]
        ages = archive["ages_ma"][:, ids][:, :, ids]
        draws = archive["draw_indices"].astype(int)
    if list(draws) != lock["tree_draws"]:
        raise ValueError("Tree draw order changed")
    summaries = []
    with gzip_writer(out/"diet_maps.csv.gz") as map_stream, gzip_writer(out/"diet_events.csv.gz") as event_stream:
        maps = csv.writer(map_stream)
        events_writer = csv.writer(event_stream)
        maps.writerow(["tree_draw", "root_prior", "map", "root_state", "events", "median_event_age_ma", "minimum_event_age_ma", "maximum_event_age_ma", "events_age_0_to_10", "events_age_10_to_25", "events_age_ge_25"])
        events_writer.writerow(["tree_draw", "root_prior", "map", "parent_node", "child_node", "branch_event", "event_age_ma", "state_from", "state_to", "age_fraction_root"])
        for index, draw in enumerate(draws):
            tree = make_tree(ages[index])
            for prior_index, (label, prior) in enumerate([("uniform", np.array([.5, .5])), ("observed_frequency", np.array([1-states.mean(), states.mean()]))]):
                fitted = fit_rate(tree, states, prior)
                q = fitted["rate"]
                cache = pruning(tree, states, q, prior)
                rng = np.random.default_rng(np.random.SeedSequence([SEED, 9901, int(draw), prior_index]))
                all_ages = []
                counts = []
                roots = []
                map_medians = []
                bins_all = np.zeros(3, dtype=int)
                for number in range(MAPS):
                    root_state, rows = sample_map(tree, states, q, prior, rng, cache)
                    event_ages = np.array([row[3] for row in rows])
                    bins = np.histogram(event_ages, bins=AGE_BOUNDS_MA)[0]
                    median = float(np.median(event_ages)) if len(rows) else np.nan
                    smallest = float(np.min(event_ages)) if len(rows) else np.nan
                    largest = float(np.max(event_ages)) if len(rows) else np.nan
                    maps.writerow([int(draw), label, number, root_state, len(rows), median, smallest, largest, *bins])
                    for parent, child, event, age, initial, final in rows:
                        events_writer.writerow([int(draw), label, number, parent, child, event, age, initial, final, age/tree.age[tree.root]])
                    all_ages.extend(event_ages.tolist())
                    counts.append(len(rows)); roots.append(root_state); map_medians.append(median)
                    bins_all += bins
                summary = dict(tree_draw=int(draw), root_prior=label, species=len(states), fruit_species=int(states.sum()),
                               tree_root_age_ma=float(tree.age[tree.root]), cophenetic_max_error=tree.max_age_error,
                               root_prior_fruit=float(prior[1]), root_posterior_fruit=float(cache[3][1]),
                               map_root_fruit_fraction=float(np.mean(roots)), maps=MAPS,
                               event_count_mean=float(np.mean(counts)), zero_event_maps=int(np.sum(np.array(counts)==0)),
                               total_mapped_events=len(all_ages), **fitted)
                summary.update({"event_count_"+k:v for k,v in finite_quantiles(counts).items()})
                summary.update({"pooled_event_age_ma_"+k:v for k,v in finite_quantiles(all_ages).items()})
                summary.update({"map_median_event_age_ma_"+k:v for k,v in finite_quantiles(map_medians).items()})
                summary.update(dict(zip(["mapped_events_age_0_to_10", "mapped_events_age_10_to_25", "mapped_events_age_ge_25"], bins_all.tolist())))
                summaries.append(summary)
                print(json.dumps({k: summary[k] for k in ["tree_draw", "root_prior", "rate", "boundary", "event_count_mean", "root_posterior_fruit"]}), flush=True)
    pd.DataFrame(summaries).to_csv(out/"diet_summary.csv", index=False, float_format="%.17g")
    known[["species", "det_fruit", "family"]].assign(fruit_majority=states).to_csv(out/"diet_species.csv", index=False)
    verification = synthetic_checks()
    (out/"diet_verification.json").write_text(json.dumps(verification, indent=2)+"\n")
    metadata = dict(status="EXECUTED_CONDITIONAL_BINARY_MK_MAPS", seed=SEED, maps_per_tree_prior=MAPS,
                    code_sha256=sha256(Path(__file__)), protocol_sha256=sha256(HERE/"PROTOCOL.md"),
                    inputs={str(p.relative_to(ROOT)):sha256(p) for p in [HERE/"inputs/species_roster.csv", HERE/"inputs/source_lock.json", ages_path]},
                    software=dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__),
                    rate_bounds_per_myr=RATE_BOUNDS, age_bins_ma=[0,10,25,"infinity"],
                    state_definition="det_fruit > 50, missing values excluded",
                    model="binary symmetric Mk; homogeneous q; root prior uniform or observed tip frequency",
                    conditional_mapping="pruning node states; parity-conditioned Poisson branch jumps; uniform event times given jump count",
                    limitations=["Conditional on fitted q and each dated tree; no rate posterior integrated", "Two root priors are sensitivity assumptions, not independent analyses", "Observed-tip-frequency root prior is data-dependent", "No dietary measurement or classification error propagated", "Events in Ma are inferred histories under Mk, not empirically dated transitions", "Do not rank event ages against continuous-trait contrast-energy D", "Sampled 20 trees are not independent ecological replicates"],
                    outputs={p.name:sha256(p) for p in sorted(out.glob("diet_*")) if p.is_file() and p.name!="diet_metadata.json"})
    (out/"diet_metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--self-test", action="store_true", help="Synthetic inputs only; no writes")
    group.add_argument("--run", action="store_true", help="Run empirical analysis after code freeze")
    args = parser.parse_args()
    if args.self_test:
        print(json.dumps(synthetic_checks(), indent=2))
    else:
        run()
