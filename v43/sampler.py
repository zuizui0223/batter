"""Conditional upper counts given species totals and the panel effort ratios."""
import numpy as np
from scipy.special import gammaln


def _species(n, total, ratio, B, rng):
    """Exact finite distribution by log-scale polynomial convolution and backsampling."""
    if len(n) == 1:
        return np.full((B, 1), total, dtype=np.int64)
    if total == 0 or total == n.sum():
        return np.broadcast_to(n if total else np.zeros_like(n), (B, len(n)))

    # P(k | sum k) is proportional to the product of choose(n_i, k_i) r_i^k_i.
    # Sampling lower counts instead inverts the odds. A common multiplier cancels.
    lower = total > n.sum() - total
    target = n.sum() - total if lower else total
    log_r = np.log(ratio) * (-1 if lower else 1)
    log_r -= log_r.mean()
    order = np.argsort(n, kind="stable")
    cells = []
    prefix = [np.zeros(1)]
    for i in order:
        k = np.arange(min(n[i], target) + 1)
        coeff = gammaln(n[i]+1) - gammaln(k+1) - gammaln(n[i]-k+1) + k*log_r[i]
        cells.append(coeff)
        if i == order[-1]:
            break
        # prefix[j][k] is log weight for k successes among the first j panels.
        prev = prefix[-1]
        acc = np.full(min(target+1, len(prev)+len(coeff)-1), -np.inf)
        for j, c in enumerate(coeff):
            view = acc[j:j+len(prev)]
            np.logaddexp(view, c + prev[:len(view)], out=view)
        prefix.append(acc)

    simulated = np.empty((B, len(n)), dtype=np.int64)
    left = np.full(B, target, dtype=np.int64)
    for j in range(len(order)-1, 0, -1):
        i, prev = order[j], prefix[j]
        u = rng.random(B)
        for s in np.unique(left):
            ids = np.flatnonzero(left == s)
            k = np.arange(max(0, s-len(prev)+1), min(s, n[i])+1)
            mass = cells[j][k] + prev[s-k]
            cdf = np.cumsum(np.exp(mass - mass.max()))
            simulated[ids, i] = k[np.searchsorted(cdf / cdf[-1], u[ids], side="right")]
        left -= simulated[:, i]
    simulated[:, order[0]] = left
    return n - simulated if lower else simulated


def draw(n, upper, ratio, species, B, seed):
    """Return B x rows integer counts in input order. Ratio is upper/lower effort."""
    n, upper, ratio = [np.asarray(x, dtype=float) for x in (n, upper, ratio)]
    species = np.asarray(species)
    if n.ndim != 1 or any(x.shape != n.shape for x in (upper, ratio, species)):
        raise ValueError("All inputs must be one-dimensional arrays of the same length")
    if not isinstance(B, (int, np.integer)) or B < 1:
        raise ValueError("B must be a positive integer")
    if (not np.isfinite(ratio).all() or (ratio <= 0).any()
            or not np.isfinite(n).all() or not np.isfinite(upper).all()
            or (n % 1 != 0).any() or (upper % 1 != 0).any()
            or (upper < 0).any() or (upper > n).any()):
        raise ValueError("Invalid effort ratios or counts")
    n, upper = n.astype(np.int64), upper.astype(np.int64)
    groups = {}
    for i, key in enumerate(species):
        if key is None or key != key:
            raise ValueError("Missing species label")
        groups.setdefault(key, []).append(i)
    rng = np.random.default_rng(seed)
    out = np.empty((B, len(n)), dtype=np.int64)
    for idx in groups.values():
        total = upper[idx].sum()
        block = _species(n[idx], total, ratio[idx], B, rng)
        if (block < 0).any() or (block > n[idx]).any() or (block.sum(axis=1) != total).any():
            raise ArithmeticError("Invalid conditional draw")
        out[:, idx] = block
    return out


if __name__ == "__main__":
    # With two upper records among two panels of two, odds 2:1 give weights 1,8,4.
    a = draw([2, 2], [1, 1], [2, 1], ["s", "s"], 100000, 43)
    np.testing.assert_allclose(np.bincount(a[:, 0])/len(a), np.array([1, 8, 4])/13, atol=.005, rtol=0)
    b = draw([2, 2], [0, 2], [4, 2], ["s", "s"], 100000, 43)
    np.testing.assert_array_equal(a, b)
    n = np.array([4, 3, 7, 2, 1, 0, 1, 4])
    k = np.array([4, 1, 5, 0, 1, 0, 1, 0])
    r = np.array([2., .3, 1., .1, 1., 3., 1., 1.])
    labels = list("abacdadc")
    u = draw(n, k, r, labels, 1000, 77)
    np.testing.assert_array_equal(u, n - draw(n, n-k, 1/r, labels, 1000, 77))
    np.testing.assert_array_equal(u, draw(n, k, r, labels, 1000, 77))
    print("PASS conditional sampler: two-panel probabilities, margins, scaling, complements, seed")
