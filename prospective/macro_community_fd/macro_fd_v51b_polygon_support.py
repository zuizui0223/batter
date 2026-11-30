"""V51B: join admitted native range polygons to the fixed forest mask.
Census only: no climate/structure contrasts, ecological predictions, or fitting.
"""
import collections
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import sqlite3
import zipfile

import numpy as np
import requests

from macro_fd_v51a_polygon_source import norm, pinned_json
from macro_fd_v51b_geometry import read_gpkg, periodic_geometry, classify, selftest as geometry_selftest
from macro_fd_v51b_support_core import SupportGrid, REGIONS, GRAINS, common_rows, gate, selftest as support_selftest

OUT = Path("macro_fd_v51b_support_result.json")
CSV = Path("macro_fd_v51b_support.csv")
MASKS = Path("macro_fd_v51b_membership.npz")
ENV_ZIP = "d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1"
ENV_JSON = "b4627fc21e59b0bb553c0109eb8a5e4c29a8755f0684f1c0513639db4fcc5b15"
ENV_NPZ = "885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f"
GRID_SHA = "863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f"
GPKG_SHA = "3ae3fea1fd3c8d94828113f6263fa203bcdea22fd16053326e4b5df17f7500f7"

def save(o):
    OUT.write_text(json.dumps(o, indent=2, allow_nan=False)+"\n")
    print("V51B", o["status"], o.get("current_species",""), flush=True)

def sha(b):
    return hashlib.sha256(b).hexdigest()

def file_sha(p):
    with open(p,"rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def small_artifact(i, expected):
    url=f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{i}/zip"
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
        r.raise_for_status()
        b=bytearray()
        for x in r.iter_content(65536):
            b.extend(x)
            assert len(b)<=2*1024**2
    assert sha(b)==expected,"artifact hash mismatch"
    z=zipfile.ZipFile(io.BytesIO(b))
    assert z.testzip() is None
    return z

def admission(o):
    old=pinned_json(15395488709,"e7b7e0977f13b5550cf2ebda6c6c2ad055cbc7dd4ff2d330eb76399c0fb49c66","macro_fd_v51a_result.json","2cb740a293cca14e32dcb80a541bde8036b3ecbe90689ec81c40ef35ac341a62")
    new=json.loads(Path("macro_fd_v51a_result.json").read_text())
    assert old["status"]==new["status"]=="SOURCE_SCHEMA_COMPLETE"
    for k in ("metadata_receipt","archive_receipt","members","geopackage_receipt","geopackage_schema","taxonomic_support"):
        assert old[k]==new[k],"polygon source replay mismatch: "+k
    assert new["geopackage_receipt"]["sha256"]==GPKG_SHA and new["geopackage_receipt"]["crc_verified"]
    p=Path("v51a_source.gpkg")
    assert p.stat().st_size==6393184256 and file_sha(p)==GPKG_SHA,"local GeoPackage checksum mismatch"
    # The original archive is not needed once its exact extracted bytes have been verified.
    Path("MDD_Chiroptera.zip").unlink()
    o["polygon_source"]={"receipt_artifact":15395488709,"sha256":GPKG_SHA,"bytes":p.stat().st_size,"schema":new["geopackage_schema"]}
    v50=pinned_json(15391250147,"fd181a49fd0f117f7b5fed50301441d9016c383045d147cbb52040b02ddb3070","macro_fd_v50_result.json","939042f1b020351d678038eed2f76f34ec41ad98d834378d2860b55289b9f6fc")
    v34=pinned_json(15311020232,"94098899d8cacb670adcf5256616cb291a513dea6702f58633e25ac806042143","macro_fd_v34_result.json","2db3810d9e323f62e6b5e2a384b1fb6ffe3711785ab6bef534cf9fff8c2b02f1")
    names=sorted(new["taxonomic_support"]["matched_names"])
    assert len(names)==len(set(names))==160
    assert set(v34["roster"]["joint_names"])-set(names)=={"hipposideros_commersoni"}
    excluded=set(names)&set(v50["excluded_names"])
    assert len(excluded)==40 and set(new["taxonomic_support"]["matched_excluded_names"])==excluded
    with small_artifact(15310012081,"81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4") as z:
        rec=json.loads(z.read("receipt.json"))
        assert rec["document_sha256"]=="57db901cdf23124ba02355a6b54622ee741c9258707e2400219d9dcb57560f16"
        raw=z.read("candidate_table.csv")
        rows=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    fam={norm(r["Species"]):r["Family"].strip().casefold() for r in rows}
    assert len(rows)==len(fam)==329 and set(names)<=set(fam)
    assert all(fam[s] for s in names)
    assert {s for s in names if fam[s] in {"rhinolophidae","hipposideridae"} or s.startswith("plecotus_")}==excluded
    o["roster"]={"names":names,"excluded_names":sorted(excluded),"family_source":"same acoustic source as V50","family_by_species":{s:fam[s] for s in names},"trait_member_sha256":sha(raw)}
    return p,names,excluded,fam

def environment(o):
    with small_artifact(15396445256,ENV_ZIP) as z:
        b=z.read("macro_fd_v51b_environment_result.json")
        raw=z.read("macro_fd_v51b_availability.npz")
    assert sha(b)==ENV_JSON and sha(raw)==ENV_NPZ
    e=json.loads(b)
    assert e["status"]=="ENVIRONMENT_MASK_COMPLETE"
    assert e["mask"]["sha256"]==ENV_NPZ and e["mask"]["canonical_row_col_region_sha256"]==GRID_SHA
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:
        row,col,rid,t,shape,regions,epsg=[a[k].copy() for k in ("row","col","region","transform","shape","regions","epsg")]
    assert len(row)==167361 and row.shape==col.shape==rid.shape and tuple(shape)==(965,2881) and int(epsg)==6933
    assert tuple(regions)==REGIONS and list(t)==e["grid"]["transform"]
    assert np.array_equal(np.bincount(rid),[7457,28257,36249,55513,35895,3990])
    assert sha(np.c_[row,col,rid].astype("<i4").tobytes())==GRID_SHA
    assert np.all((row>=0)&(row<shape[0])&(col>=0)&(col<shape[1]))
    assert t[0]==12000 and t[1]==0 and t[3]==0 and t[4]==-12000
    x=t[2]+(col+.5)*t[0]
    y=t[5]+(row+.5)*t[4]
    grid=SupportGrid(row,col,regions[rid])
    o["environment"]={"artifact":15396445256,"mask_sha256":ENV_NPZ,"canonical_grid_sha256":GRID_SHA,"cells":len(row),"regions":e["census"]}
    return grid,x,y,rid

def census_summary(c,names,excluded,fam):
    common=common_rows(c)
    reduced={(s,r) for s,r in common if s not in excluded}
    report={"grains":{},"common":gate(common,fam),"excluded":gate(reduced,fam),
            "common_rows":[list(k) for k in sorted(common)],"excluded_rows":[list(k) for k in sorted(reduced)]}
    for g in GRAINS:
        rows={(s,r) for s in names for r in REGIONS if c[s][g][r]["pass"]}
        report["grains"][str(g)]={"all":gate(rows,fam),"excluded":gate({(s,r) for s,r in rows if s not in excluded},fam)}
    return report

def main():
    o={"status":"START","scope":"outcome-blind species-range support census; no biological scores",
       "contract":"14ce7c23a229a6d8beda5926bdf6a860981a5ba6",
       "geometry_clarification":"bddacb23c8331d46e168eef4e6668ae7886d0da1"}
    save(o)
    try:
        support_selftest();geometry_selftest()
        o["status"]="SOURCE_REPLAY";save(o)
        p,names,excluded,fam=admission(o)
        grid,x,y,rid=environment(o)
        m24=np.empty((len(names),grid.n),dtype=np.int8)
        m12=np.empty_like(m24)
        areas=np.empty(len(names))
        c24={};c12={};o["geometry_audit"]={}
        with sqlite3.connect(p.resolve().as_uri()+"?mode=ro",uri=True) as db:
            assert db.execute("SELECT table_name,geometry_type_name,srs_id FROM gpkg_geometry_columns").fetchall()==[("MDD_Chiroptera","MULTIPOLYGON",4326)]
            rows=db.execute('SELECT fid,sciname,"order",family FROM MDD_Chiroptera').fetchall()
            assert len(rows)==1426 and len({r[0] for r in rows})==1426
            index=collections.defaultdict(list)
            for fid,sc,order,fa in rows:
                if norm(sc) in fam and norm(sc) in names:
                    assert norm(order)=="chiroptera"
                    index[norm(sc)].append((fid,fa))
            missing=sorted(set(names)-set(index))
            o["geometry_taxonomy"]={"missing_names":missing,"feature_counts":{s:len(v) for s,v in sorted(index.items())},
                "family_differences":{s:sorted({str(f) for _,f in v if str(f).strip().casefold()!=fam[s]}) for s,v in index.items() if any(str(f).strip().casefold()!=fam[s] for _,f in v)}}
            if missing:
                o["status"]="GEOMETRY_TAXONOMIC_SUPPORT_STOP";save(o);return
            for i,s in enumerate(names):
                o["status"]="CLASSIFY_SPECIES"
                o["current_species"]=s
                save(o)
                gg=[]
                for fid,_ in index[s]:
                    hit=db.execute("SELECT geom FROM MDD_Chiroptera WHERE fid=?",(fid,)).fetchall()
                    assert len(hit)==1 and hit[0][0] is not None
                    gg.append(read_gpkg(hit[0][0]))
                g,audit=periodic_geometry(gg)
                del gg
                a,b=classify(g,x,y)
                del g
                m24[i]=a;m12[i]=b
                areas[i]=audit["global_native_area_km2"]
                c24[s]=grid.census(a);c12[s]=grid.census(b)
                audit["features"]=len(index[s])
                audit["cell_membership_counts"]={str(guard):{r:{"inside":int(((m==1)&(rid==j)).sum()),"outside":int(((m==-1)&(rid==j)).sum()),"ambiguous":int(((m==0)&(rid==j)).sum())} for j,r in enumerate(REGIONS)} for guard,m in ((24,a),(12,b))}
                o["geometry_audit"][s]=audit
        assert len(c24)==len(c12)==160
        o.pop("current_species",None)
        o["support"]={str(guard):census_summary(c,names,excluded,fam) for guard,c in ((24,c24),(12,c12))}
        with CSV.open("w",newline="") as f:
            cols=["guard_km","grain","species","genus","family","region","mixed_blocks","inside_cells","outside_cells","inside_tiles","outside_tiles","pass","focal_excluded"]
            w=csv.DictWriter(f,fieldnames=cols)
            w.writeheader()
            for guard,c in ((24,c24),(12,c12)):
                for s in names:
                    for gr in GRAINS:
                        for r in REGIONS:
                            w.writerow({"guard_km":guard,"grain":gr,"species":s,"genus":s.split("_")[0],"family":fam[s],"region":r,"focal_excluded":s in excluded,**c[s][gr][r]})
        # These are derived ternary labels for the fixed forest mask, not source geometries.
        np.savez_compressed(MASKS,names=np.asarray(names),guard24=m24,guard12=m12,global_area_km2=areas,
                           grid_sha256=np.array(GRID_SHA),source_doi=np.array("10.5281/zenodo.6644198"))
        o["outputs"]={"support_csv_sha256":file_sha(CSV),"membership_sha256":file_sha(MASKS),
            "membership24_canonical_sha256":sha(m24.tobytes()),"membership12_canonical_sha256":sha(m12.tobytes()),
            "membership_shape":list(m24.shape)}
        primary=o["support"]["24"]
        o["primary_support_pass"]=bool(primary["common"]["pass"] and primary["excluded"]["pass"])
        o["status"]="V51B_SUPPORT_PASS" if o["primary_support_pass"] else "V51B_FROZEN_SUPPORT_STOP"
        save(o)
    except Exception as e:
        o["last_status"]=o["status"]
        o["status"]="GEOMETRY_OR_SOURCE_STOP"
        o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError,sqlite3.Error)):
            o["validation"]=str(e)[:250]
        save(o)
        raise

if __name__=="__main__":
    main()
