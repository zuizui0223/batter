"""V51B projected, periodic range geometry and exact center-to-boundary guards."""
import math
import struct
import numpy as np
import shapely
from shapely.geometry import Polygon, MultiPolygon, LineString, box
from shapely.affinity import translate
from shapely.strtree import STRtree
from pyproj import Transformer

PROJ = Transformer.from_crs(4326, 6933, always_xy=True, force_over=True)
HALF = float(PROJ.transform(180., 0.)[0])
PERIOD = 2 * HALF
YMAX = float(PROJ.transform(0., 90.)[1])
GUARD = 24000.


def polygons(g):
    if g.is_empty or g.geom_type not in ('Polygon', 'MultiPolygon'):
        raise ValueError('empty or nonpolygonal geometry')
    return [g] if g.geom_type == 'Polygon' else list(g.geoms)


def read_gpkg(blob):
    b = bytes(blob)
    assert len(b) >= 9 and b[:2] == b'GP' and b[2] == 0
    flags = b[3]
    assert not (flags & 0b11110000), 'empty, extended or reserved GeoPackage flags'
    envelope = (flags >> 1) & 7
    size = {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}[envelope]
    assert struct.unpack_from(('<' if flags & 1 else '>') + 'i', b, 4)[0] == 4326
    g = shapely.from_wkb(b[8+size:])
    assert not g.has_z and not g.has_m
    polygons(g)
    return g


def unwrap_ring(ring, target=None):
    a = np.array(ring.coords, dtype=float)
    assert a.ndim == 2 and a.shape[1] == 2 and len(a) >= 4
    assert np.isfinite(a).all() and (np.abs(a[:, 0]) <= 180 + 1e-8).all() and (np.abs(a[:, 1]) <= 90).all()
    assert np.allclose(a[0], a[-1], atol=1e-9, rtol=0), 'open source ring'
    a[:, 0] = np.clip(a[:, 0], -180., 180.)
    delta = (np.diff(a[:, 0]) + 180.) % 360. - 180.
    assert not np.any(np.isclose(np.abs(delta), 180., atol=1e-9, rtol=0)), 'ambiguous 180 degree edge'
    a[:, 0] = np.unwrap(a[:, 0], period=360.)
    assert np.allclose(a[0], a[-1], atol=1e-7, rtol=0), 'longitude winding not closed'
    a[-1] = a[0]
    assert np.ptp(a[:, 0]) < 360 - 1e-7, 'whole period ring'
    center = (a[:, 0].max() + a[:, 0].min()) / 2
    shift = -360 * math.floor((center + 180.) / 360.) if target is None else 360 * round((target-center)/360.)
    a[:, 0] += shift
    return a, center+shift


def project(p):
    return shapely.transform(shapely.segmentize(p, .1), PROJ.transform, interleaved=False)


def merged(parts):
    assert parts
    g = parts[0] if len(parts) == 1 else MultiPolygon(parts)
    if not g.is_valid:
        g = shapely.union_all(parts)
    polygons(g)
    assert g.is_valid and g.area > 0, 'invalid union'
    return g


def periodic_geometry(geometries):
    parts = []
    audit = {'source_parts': 0, 'repaired_parts': 0, 'repair_area_delta_abs_m2': 0., 'original_part_area_m2': 0., 'unwrapped_parts': 0}
    for g in geometries:
        for p in polygons(g):
            audit['source_parts'] += 1
            shell, center = unwrap_ring(p.exterior)
            holes = [unwrap_ring(r, center)[0] for r in p.interiors]
            if np.any(np.abs(shell[:, 0] - np.array(p.exterior.coords)[:, 0]) > 1e-7):
                audit['unwrapped_parts'] += 1
            q = Polygon(shell, holes)
            raw = project(q)
            old = float(raw.area)
            assert np.isfinite(old) and old >= 0
            audit['original_part_area_m2'] += old
            if q.is_valid:
                pp = [raw]
            else:
                audit['repaired_parts'] += 1
                fixed = shapely.make_valid(q, method='structure', keep_collapsed=False)
                pp = [project(v) for v in polygons(fixed)]
                audit['repair_area_delta_abs_m2'] += abs(sum(v.area for v in pp) - old)
            for v in pp:
                assert v.is_valid and not v.is_empty and v.area > 0 and v.geom_type == 'Polygon', 'projected part invalid/collapsed'
                parts.append(v)
    assert audit['original_part_area_m2'] > 0
    ratio = audit['repair_area_delta_abs_m2'] / audit['original_part_area_m2']
    audit['repair_area_relative_abs'] = ratio
    assert ratio <= .01, 'projected repair area change exceeds 1 percent'
    # Include copies near the seam and merge before computing boundaries.
    copies = []
    for p in parts:
        xmin, _, xmax, _ = p.bounds
        lo = math.ceil((-HALF-GUARD-xmax)/PERIOD)
        hi = math.floor((HALF+GUARD-xmin)/PERIOD)
        assert lo <= hi and hi-lo <= 2
        copies.extend(p if k == 0 else translate(p, xoff=k*PERIOD) for k in range(lo, hi+1))
    g = merged(copies)
    area = float(g.intersection(box(-HALF, -YMAX, HALF, YMAX)).area / 1e6)
    assert np.isfinite(area) and area > 0
    audit['periodic_parts'] = len(copies)
    audit['global_native_area_km2'] = area
    return g, audit


def classify(g, x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    assert x.shape == y.shape and x.ndim == 1 and np.isfinite(x).all() and np.isfinite(y).all()
    assert (np.abs(x) <= HALF+1e-6).all()
    shapely.prepare(g)
    inside = shapely.contains_xy(g, x, y)
    chunks = []
    for p in polygons(g):
        for ring in [p.exterior, *p.interiors]:
            xy = np.array(ring.coords)
            chunks.extend(LineString(xy[i:min(i+129, len(xy))]) for i in range(0, len(xy)-1, 128))
    assert chunks
    tree = STRtree(chunks)
    near = np.full(len(x), np.inf)
    for start in range(0, len(x), 8192):
        stop = min(start+8192, len(x))
        points = shapely.points(x[start:stop], y[start:stop])
        idx, dist = tree.query_nearest(points, max_distance=GUARD, return_distance=True, all_matches=False)
        assert np.isfinite(dist).all() and (dist >= 0).all()
        np.minimum.at(near, start+idx[0], dist)
    side = np.where(inside, 1, -1).astype(np.int8)
    a, b = side.copy(), side.copy()
    a[near < 24000.] = 0
    b[near < 12000.] = 0
    assert np.all((a == 0) | (a == b))
    return a, b


def selftest():
    g = box(-50000, -50000, 50000, 50000)
    x = [0, 30000, 45000, 70000, 80000, 50000, 26000, 38000]
    a, b = classify(g, x, np.zeros(len(x)))
    assert a.tolist() == [1,0,0,0,-1,0,1,0]
    assert b.tolist() == [1,1,0,-1,-1,0,1,1]
    g = Polygon([(-100000,-100000),(100000,-100000),(100000,100000),(-100000,100000)],
                [[(-50000,-50000),(50000,-50000),(50000,50000),(-50000,50000)]])
    a,b=classify(g,[0,60000,75000,140000],[0,0,0,0])
    assert a.tolist() == [-1,0,1,-1]
    crossed = Polygon([(179,-1),(-179,-1),(-179,1),(179,1)])
    split = MultiPolygon([box(179,-1,180,1), box(-180,-1,-179,1)])
    gc, ac = periodic_geometry([crossed]); gs, ass = periodic_geometry([split])
    assert np.isclose(ac['global_native_area_km2'], ass['global_native_area_km2'], rtol=1e-10)
    x,y=PROJ.transform([179.99,-179.99,178.,-178.],[0.,0.,0.,0.])
    ca,cb=classify(gc,x,y); sa,sb=classify(gs,x,y)
    assert ca.tolist()==sa.tolist()==[1,1,-1,-1] and np.array_equal(cb,sb)
    # Verify spatial index against direct exact boundary distance on deterministic points.
    rng=np.random.default_rng(20261201)
    x,y=rng.uniform(-150000,150000,(2,100))
    ca,cb=classify(g,x,y)
    pts=shapely.points(x,y); dist=shapely.distance(pts,g.boundary)
    side=np.where(shapely.contains(g,pts),1,-1)
    assert np.array_equal(ca,np.where(dist<24000,0,side))
    assert np.array_equal(cb,np.where(dist<12000,0,side))
    raw=b'GP'+bytes([0,1])+struct.pack('<i',4326)+shapely.to_wkb(crossed)
    assert read_gpkg(raw).equals(crossed)
    print('V51B_GEOMETRY_SELFTEST_PASS', flush=True)


if __name__ == '__main__':
    selftest()
