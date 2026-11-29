"""V42 Torino 257-site codebook and repeated-buffer support audit."""
import hashlib,io,json,os,subprocess,zipfile
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np,pandas as pd,requests
from pyproj import Transformer
import macro_fd_v38_biotime_admission as b
OUT=Path("macro_fd_v42_result.json")
TMP=Path("v42_inputs")
FILES={
 "BtC_dataset.csv":(60043391,575402,"78fb9e670c6f6f0f69533ceb613db78b","6e03d0d4a2d361fbe29ae36ebe8038b724243bfc9dce2ce09199a4c3e68288a9"),
 "BtC_dataset_metadata.pdf":(60043394,179354,"62c7bdbe60f3c6ce23b2843ebda811b0",None),
}
def save(o):OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n");print("V42_STAGE",o["status"],flush=True)
def main():
    TMP.mkdir(exist_ok=True);o={"status":"START","stage":"V42 Torino codebook and spatial support audit","source":"10.6084/m9.figshare.30764177.v1","files":{}}
    try:
        c={};b.public_get("https://api.figshare.com/v2/articles/30764177/versions/1",TMP/"catalog.json",4*1024**2,c)
        j=json.loads((TMP/"catalog.json").read_text());assert j["doi"]==o["source"] and int(j["version"])==1;o["catalog"]=c;o["license"]=j.get("license")
        for name,(fid,size,md,sha) in FILES.items():
            f=[f for f in j["files"] if f["name"]==name];assert len(f)==1
            f=f[0];assert int(f["id"])==fid and int(f["size"])==size and (f.get("computed_md5") or f.get("supplied_md5"))==md
            rec={};o["files"][name]=rec
            b.public_get(f.get("downloadUrl") or f.get("download_url"),TMP/name,4*1024**2,rec,size,md)
            if sha:assert rec["sha256"]==sha
        o["status"]="FILES_VERIFIED";save(o)
        # The source codebook is separately exported for human schema verification.
        pdf=TMP/"BtC_dataset_metadata.pdf"
        assert pdf.read_bytes()[:5]==b"%PDF-"
        d=pd.read_csv(TMP/"BtC_dataset.csv")
        assert d.shape==(1799,58) and d.site.nunique()==257 and d.site.notna().all()
        oc=[x for x in d if x.startswith("o_")];assert len(oc)==20
        assert d[oc].notna().all().all() and np.isin(d[oc].to_numpy(),[0,1]).all()
        assert not d.duplicated(["site","bff_rds"]).any() and (d.groupby("site").size()==7).all()
        same=["lon_4326","lat_4326","jul_day","sp_rich",*oc]
        assert (d.groupby("site")[same].nunique(dropna=False)==1).all().all()
        t=d.drop_duplicates("site").copy();assert len(t)==257
        assert np.isfinite(t[["lon_4326","lat_4326"]].to_numpy()).all()
        assert t.lon_4326.between(6,9).all() and t.lat_4326.between(44,46).all()
        # Private coordinates are never exported. Exact equal-area anonymous block histograms.
        t["mask"]=t[oc].astype(int).astype(str).agg("".join,axis=1)
        x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(t.lon_4326,t.lat_4326)
        hist={}
        for size in (2000,4000):
            bx=np.floor(np.asarray(x)/size).astype(int);by=np.floor(np.asarray(y)/size).astype(int)
            groups=defaultdict(Counter)
            for a,z,m in zip(bx,by,t["mask"]):groups[(int(a),int(z))][m]+=1
            hist[str(size)]=[dict(sorted(v.items())) for _,v in sorted(groups.items())]
            assert sum(sum(v.values()) for v in hist[str(size)])==257
        o["sites"]={"source_rows":len(d),"unique_sites":len(t),"buffer_scales":[float(x) for x in sorted(d.bff_rds.unique())],"rows_per_site":7,"identical_site_occurrences_and_coordinates":True,
                    "occurrence_columns":oc,"positive_sites_by_label":{k:int(t[k].sum()) for k in oc},"pattern_counts":dict(Counter(t["mask"])),
                    "anonymous_block_pattern_histograms":hist,"block_counts":{k:len(v) for k,v in hist.items()},"note":"Aggregate occurrence pattern frequencies only; no source coordinates, site ID or individual labels."}
        o["status"]="COMPLETE_PENDING_CODEBOOK_REVIEW";save(o)
        print("V42_SUPPORT",json.dumps({k:v for k,v in o["sites"].items() if k not in ("pattern_counts","anonymous_block_pattern_histograms")}),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError)):o["validation"]=str(e)[:180]
        save(o);raise
if __name__=="__main__":main()
