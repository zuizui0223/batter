"""Read-only release checks and independent reconstruction of PR 104's primary forest differences."""

import argparse
import io
import json
import sqlite3
from collections import defaultdict
from contextlib import closing
from itertools import combinations
from pathlib import Path
from statistics import mean

from build_db import DEFAULT, PR104, SAME, digest, git_bytes, require, rows


def verify_pr104(db):
    panels = defaultdict(list)
    for panel, forest, method, species, low, high, effort, stratum, plant, vert, invert in db.execute("""
        SELECT l.panel_id,l.forest,l.method,l.species,l.low,l.high,l.effort_ratio,
               s.foraging_stratum,s.dphy_plant,s.dphy_vertebrate,s.dphy_invertebrate
        FROM layer_counts l JOIN foraging_strategy s USING(species)
        WHERE l.low+l.high>=5 ORDER BY l.species
    """):
        multiplier = min(30, low + high) / (low + high)
        adjusted_high = high * multiplier + 0.5
        adjusted_low = low * multiplier + 0.5
        q = 100 * adjusted_high / (adjusted_high + effort * adjusted_low)
        panels[method, forest, panel, stratum, plant, vert, invert].append((species, q))
    values = defaultdict(lambda: defaultdict(list))
    for (method, forest, *_), members in panels.items():
        for (a, qa), (b, qb) in combinations(members, 2):
            values[method, a, b][forest].append((qa, qb))
    actual = {
        (method, a, b, forest): (
            mean(y - x for x, y in data),
            mean(x for x, y in data),
            mean(y for x, y in data),
            len(data),
        )
        for (method, a, b), forests in values.items()
        if len(forests) >= 3
        for forest, data in forests.items()
    }
    reference = rows(git_bytes(PR104 + ":" + SAME + "forest_differences.csv"))
    expected = {(r["method"], r["a"], r["b"], r["forest"]): r for r in reference}
    require(
        len(expected) == len(reference) == 160 and expected.keys() == actual.keys(),
        "PR 104 forest/pair keys differ",
    )
    largest = 0
    for key, (delta, qa, qb, n) in actual.items():
        r = expected[key]
        require(n == int(r["conditions"]), str(key) + " condition count differs")
        largest = max(
            largest, abs(delta - float(r["delta"])), abs(qa - float(r["q_a"])), abs(qb - float(r["q_b"]))
        )
    require(largest < 1e-7, "PR 104 forest difference exceeds CSV rounding")
    return largest


def verify_covariances(db):
    import numpy as np

    worst = 0.0
    for tree, raw, expected_hash in db.execute(
        "SELECT tree_set,npz,sha256 FROM phylo_draw_archive JOIN sources USING(source_id)"
    ):
        require(digest(raw) == expected_hash, tree + " embedded archive checksum mismatch")
        with np.load(io.BytesIO(raw), allow_pickle=False) as archive:
            names = archive["names"]
            ages = archive["ages_ma"]
        order = np.argsort(names)
        i, j = np.triu_indices(len(names))
        expected = 1 - np.mean(ages[:, order[i], order[j]] / ages.max(axis=(1, 2))[:, None], axis=0)
        values = db.execute(
            "SELECT species_a,species_b,covariance FROM phylo_bm_covariance WHERE tree_set=? ORDER BY species_a,species_b",
            (tree,),
        ).fetchall()
        require(
            [(a, b) for a, b, _ in values] == list(zip(names[order[i]], names[order[j]])),
            tree + " covariance keys differ",
        )
        worst = max(worst, float(np.max(np.abs(expected - [v for _, _, v in values]))))
    require(worst < 1e-12, "Stored covariance differs from posterior draws")
    return worst


def verify(path):
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        db.execute("PRAGMA foreign_keys=ON")
        require(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)], "SQLite integrity check failed")
        require(not db.execute("PRAGMA foreign_key_check").fetchall(), "Foreign key violation")
        checks = {
            "version": ("PRAGMA user_version", 2),
            "source_rows": ("SELECT count(*) FROM sources", 22),
            "taxon_labels": ("SELECT count(*) FROM taxa", 1194),
            "focal_taxa": ("SELECT count(*) FROM species", 255),
            "inventory_taxa": ("SELECT count(DISTINCT species) FROM layer_counts", 194),
            "positive_taxa": ("SELECT sum(has_positive_layer_record) FROM taxon_scope", 193),
            "forests": ("SELECT count(*) FROM sites", 24),
            "panels": ("SELECT count(*) FROM panels", 27),
            "inventory_rows": ("SELECT count(*) FROM layer_counts", 594),
            "analysis_view_rows": ("SELECT count(*) FROM layer_ecology", 594),
            "analysis_view_keys": ("SELECT count(DISTINCT row_id) FROM layer_ecology", 594),
            "inventory_flag": ("SELECT sum(in_layer_inventory) FROM taxon_scope", 194),
            "middle_only_species_added_at_paranapiacaba": (
                """SELECT count(*) FROM capture_strata WHERE forest='Paranapiacaba'
                AND species='anoura_geoffroyi' AND stratum='middle' AND count=3""",
                1,
            ),
            "counted_rows": ("SELECT count(*) FROM layer_counts WHERE counts_missing=0", 592),
            "strategies": ("SELECT count(*) FROM foraging_strategy", 154),
            "reported_strategy_outside_inventory": (
                "SELECT count(*) FROM foraging_strategy WHERE species NOT IN (SELECT species FROM layer_counts)",
                0,
            ),
            "trait_source_rows": ("SELECT count(*) FROM traits_long", 5807),
            "trait_primary_values": ("SELECT count(*) FROM traits_primary", 5403),
            "trait_conflicts": ("SELECT count(*) FROM trait_conflicts", 42),
            "unmatched_chosen_trait": (
                """SELECT count(*) FROM traits_primary p LEFT JOIN traits_long l
                USING(species,trait,source_id) WHERE l.species IS NULL OR p.value IS NOT l.value OR p.unit IS NOT l.unit""",
                0,
            ),
            "phylogenetic_pairs_by_tree": ("SELECT count(*) FROM phylo_pairs", 15378),
            "phylogenetic_draw_archives": ("SELECT count(*) FROM phylo_draw_archive WHERE n_draws=20", 2),
            "phylogenetic_covariance_entries": ("SELECT count(*) FROM phylo_bm_covariance", 15627),
            "covariance_missing_dated_pair": (
                """SELECT count(*) FROM (SELECT tree_set,species_a,species_b FROM phylo_pairs
                EXCEPT SELECT tree_set,species_a,species_b FROM phylo_bm_covariance)""",
                0,
            ),
            "native_band_rows": ("SELECT count(*) FROM native_capture_strata", 117),
            "native_species": ("SELECT count(DISTINCT species) FROM native_capture_strata", 28),
            "native_panel_species": (
                "SELECT count(*) FROM (SELECT DISTINCT panel_id,species FROM native_capture_strata)",
                39,
            ),
            "incomplete_native_strata": (
                """SELECT count(*) FROM (SELECT panel_id,species FROM native_capture_strata
                GROUP BY panel_id,species HAVING count(*)<>3)""",
                0,
            ),
            "open_upper_salto": (
                """SELECT count(*) FROM native_capture_strata WHERE panel_id='SaltoMorato|capture|pooled'
                AND stratum='upper' AND height_hi_m IS NULL""",
                25,
            ),
            "mixed_representations": (
                """SELECT count(*) FROM (SELECT panel_id FROM capture_strata
                GROUP BY panel_id HAVING count(DISTINCT representation)>1)""",
                0,
            ),
            "capture_panels_missing_from_view": (
                """SELECT count(*) FROM panels WHERE method='capture'
                AND panel_id NOT IN (SELECT panel_id FROM capture_strata)""",
                0,
            ),
            "old_capture_species_missing_from_view": (
                """SELECT count(*) FROM (SELECT panel_id,species FROM layer_counts
                WHERE method='capture' EXCEPT SELECT panel_id,species FROM capture_strata)""",
                0,
            ),
            "two_band_rows_with_wrong_height_link": (
                """SELECT count(*) FROM multistratum_counts m
                LEFT JOIN layer_counts l ON (l.forest,l.condition,l.species,l.method)=(m.forest,m.condition,m.species,'capture')
                WHERE json_array_length(m.counts)=2 AND (l.row_id IS NULL OR l.low IS NOT json_extract(m.counts,'$[0]')
                OR l.high IS NOT json_extract(m.counts,'$[1]') OR l.effort_ratio IS NOT json_extract(m.relative_effort,'$[1]'))""",
                0,
            ),
            "stats_for_acoustic_sites": ("SELECT count(*) FROM acoustic_gedi_profile", 9),
            "full_acoustic_profiles": (
                "SELECT count(*) FROM acoustic_gedi_profile WHERE primary_index IS NOT NULL",
                5,
            ),
            "complete_forest_bands": (
                """SELECT count(*) FROM (SELECT forest FROM gedi_profile_band GROUP BY forest HAVING count(*)=16)""",
                5,
            ),
            "gedi_5m_bands": ("SELECT count(*) FROM gedi_profile_band", 80),
            "forests_with_structure_index": (
                "SELECT count(*) FROM site_vegetation WHERE gedi12km_profile IS NOT NULL",
                14,
            ),
        }
        report = {}
        for label, (query, expected) in checks.items():
            value = db.execute(query).fetchone()[0]
            require(value == expected, f"{label}: {value!r} vs expected {expected!r}")
            report[label] = value
        report["largest_covariance_error"] = verify_covariances(db)
        ready = db.execute("""SELECT count(*),count(DISTINCT species),count(DISTINCT forest) FROM layer_ecology
            WHERE records>0 AND body_mass>0 AND aspect_ratio>0 AND peak_frequency>0
            AND foraging_stratum IS NOT NULL AND in_tree_126=1 AND gedi12km_profile IS NOT NULL""").fetchone()
        require(ready == (244, 55, 14), "Joined observation/trait/tree/forest support differs")
        report["joint_panel_species_rows_species_forests"] = ready
        native = db.execute(
            "SELECT forest,count(*),sum(count) FROM capture_strata WHERE representation='native_three_layer' GROUP BY forest ORDER BY forest"
        ).fetchall()
        require(
            native == [("Paranapiacaba", 42, 117), ("SaltoMorato", 75, 1200)],
            "Unexpected native campaign totals",
        )
        report["native_capture_totals"] = native
        report["pr104_comparisons"] = 160
        report["pr104_max_error_pp"] = verify_pr104(db)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", nargs="?", type=Path, default=DEFAULT)
    print(json.dumps(verify(parser.parse_args().database), indent=2))
