"""V51B outcome-blind census on already admitted 12-km forest cells.
No geometry loading, environmental contrasts, model fitting or scoring here.
"""
import numpy as np

REGIONS = ("Europe", "North_America", "East_Asia", "South_America", "Africa", "Australasia")
GRAINS = (40, 80)
TILE = 8
MIN_BLOCK_CELLS = 96
MIN_BLOCK_TILES = 3
MIN_BLOCKS = 3
MIN_REGION_CELLS = 480
MIN_REGION_TILES = 15


class SupportGrid:
    def __init__(self, row, col, region):
        row, col, region = map(np.asarray, (row, col, region))
        assert row.ndim == col.ndim == region.ndim == 1
        assert len(row) == len(col) == len(region)
        assert np.issubdtype(row.dtype, np.integer) and np.issubdtype(col.dtype, np.integer)
        assert np.all(row >= 0) and np.all(col >= 0)
        assert len(np.unique(np.c_[row, col], axis=0)) == len(row)
        assert set(region.tolist()) <= set(REGIONS)
        self.n = len(row)
        rid = np.array([REGIONS.index(x) for x in region], dtype=np.int64)
        self.tiles, first, ti = np.unique(
            np.c_[rid, row // TILE, col // TILE], axis=0,
            return_index=True, return_inverse=True)
        self.ti = ti.ravel()
        self.groups = {}
        for g in GRAINS:
            assert g % TILE == 0
            blocks, bi = np.unique(np.c_[rid, row // g, col // g], axis=0, return_inverse=True)
            bi = bi.ravel()
            tb = bi[first]
            assert np.array_equal(tb[self.ti], bi)
            self.groups[g] = (blocks, bi, tb)

    def census(self, membership):
        """1=inside; -1=outside; 0=boundary/unknown. Every row is an available cell."""
        m = np.asarray(membership)
        assert m.shape == (self.n,) and np.isin(m, (-1, 0, 1)).all()
        tile_side = [np.bincount(self.ti[m == s], minlength=len(self.tiles)) > 0 for s in (1, -1)]
        result = {}
        for g, (blocks, bi, tb) in self.groups.items():
            nc = np.stack([np.bincount(bi[m == s], minlength=len(blocks)) for s in (1, -1)], axis=1)
            nt = np.stack([np.bincount(tb[t], minlength=len(blocks)) for t in tile_side], axis=1)
            mixed = (nc >= MIN_BLOCK_CELLS).all(1) & (nt >= MIN_BLOCK_TILES).all(1)
            assert np.all(nt <= nc)
            out = {}
            for i, r in enumerate(REGIONS):
                k = mixed & (blocks[:, 0] == i)
                cs = nc[k].sum(0)
                ts = nt[k].sum(0)
                nb = int(k.sum())
                out[r] = {
                    "mixed_blocks": nb,
                    "inside_cells": int(cs[0]), "outside_cells": int(cs[1]),
                    "inside_tiles": int(ts[0]), "outside_tiles": int(ts[1]),
                    "pass": bool(nb >= MIN_BLOCKS and (cs >= MIN_REGION_CELLS).all() and (ts >= MIN_REGION_TILES).all()),
                }
            result[g] = out
        return result


def common_rows(censuses):
    """Return species-region keys passing both fixed block grains."""
    return {(s, r) for s, c in censuses.items() for r in REGIONS
            if all(c[g][r]["pass"] for g in GRAINS)}


def gate(rows, families):
    rows = set(rows)
    taxa = {s for s, r in rows}
    assert all(r in REGIONS for s, r in rows) and taxa <= set(families)
    assert all(families[s] for s in taxa)
    genus = lambda s: s.split("_")[0]
    by_region = {}
    for r in REGIONS:
        names = {s for s, rr in rows if rr == r}
        by_region[r] = {"species": len(names), "genera": len({genus(s) for s in names})}
    n, ng, nf = len(taxa), len({genus(s) for s in taxa}), len({families[s] for s in taxa})
    return {"rows": len(rows), "species": n, "genera": ng, "families": nf,
            "regions": by_region, "pass": bool(n >= 40 and ng >= 20 and nf >= 8 and
                all(x["species"] >= 10 and x["genera"] >= 5 for x in by_region.values()))}


def selftest():
    row, col = np.indices((240, 160)).reshape(2, -1)
    reg = np.full(row.shape, "Africa")
    grid = SupportGrid(row, col, reg)
    side = np.where(col % 40 < 20, 1, -1)
    c = grid.census(side)
    assert c[40]["Africa"] == {"mixed_blocks": 24, "inside_cells": 19200, "outside_cells": 19200,
        "inside_tiles": 360, "outside_tiles": 360, "pass": True}
    assert c[80]["Africa"]["mixed_blocks"] == 6 and c[80]["Africa"]["pass"]
    assert common_rows({"test_species": c}) == {("test_species", "Africa")}
    assert not gate(common_rows({"test_species": c}), {"test_species": "Family"})["pass"]
    # Two 96-km tiles have 128 cells, but fail the 3-tile condition at 480 km.
    row, col = np.indices((40, 40)).reshape(2, -1)
    grid = SupportGrid(row, col, np.full(row.shape, "Europe"))
    side = np.where((row < 8) & (col < 16), 1, -1)
    assert grid.census(side)[40]["Europe"]["mixed_blocks"] == 0
    # Three tiles, only 95 valid inside cells: fails area condition.
    side = np.where((row < 4) & (col < 24), 1, -1)
    side[0] = 0
    assert grid.census(side)[40]["Europe"]["mixed_blocks"] == 0
    # No boundary pixel is silently included as an outside observation.
    empty = grid.census(np.ones(len(row), dtype=int))[40]["Europe"]
    assert empty["mixed_blocks"] == empty["outside_cells"] == 0 and not empty["pass"]
    # Full geographic/taxonomic gate and exact same gate after focal exclusions.
    names = [f"genus{i}_species{j}" for i in range(20) for j in range(2)]
    families = {s: f"family{i % 8}" for i, s in enumerate(names)}
    rows = {(s, r) for s in names for r in REGIONS}
    assert gate(rows, families)["pass"]
    assert not gate({(s, r) for s, r in rows if r != "Europe"}, families)["pass"]
    assert not gate({(s, r) for s, r in rows if not s.startswith("genus0_")}, families)["pass"]
    print("V51B_SUPPORT_CORE_SELFTEST_PASS")


if __name__ == "__main__":
    selftest()
