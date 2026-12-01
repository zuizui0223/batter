"""V50: pinned BioTIME assemblage source audit; no ecology fit, no raw exports."""
import hashlib,io,json,os,re,subprocess,sys
from pathlib import Path
from urllib.parse import quote
import numpy as np
import pandas as pd
import requests,rasterio
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from macro_fd_v4_global_ranges import wing,REGIONS,META,PIN,blob
OUT=Path("v50_biotime_assemblage.json")
WORK=Path("v50_private_work")
WORK.mkdir(exist_ok=True)
RECORD=15222193
FILES={"metadata":("biotime_v2_metadata_15April25.csv","3daed71ed554888309f9f2443a847bea",10*1024**2),
       "observations":("biotime_v2_query_15April25.rds","2fed9f6c8028d4c44d80769c594be056",250*1024**2)}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V50_STAGE="+o["status"],flush=True)
def fetch(k,o):
    name,md,cap=FILES[k]
    url=f"https://zenodo.org/records/{RECORD}/files/{quote(name)}?download=1"
    p=WORK/name
    rec={"url":url,"published_md5":md}
    o["sources"][k]=rec
    with requests.get(url,stream=True,timeout=(25,120),headers={"User-Agent":"batter-research-source-audit/1.0"}) as r:
        rec.update(http=r.status_code,content_type=r.headers.get("Content-Type",""))
        r.raise_for_status()
        assert r.status_code==200
        h=hashlib.sha256();m=hashlib.md5();n=0
        with p.open("wb") as f:
            for b in r.iter_content(1024*1024):
                n+=len(b);assert n<=cap
                h.update(b);m.update(b);f.write(b)
    rec.update(bytes=n,sha256=h.hexdigest(),md5=m.hexdigest())
    assert n>0 and m.hexdigest()==md
    return p
def norm(s):
    return s.astype("string").str.strip().str.casefold().str.replace(r"\s+","_",regex=True)
def taxonomy(o):
    p=Path("phylacine")
    assert subprocess.check_output(["git","-C",str(p),"rev-parse","HEAD"],text=True).strip()==PIN
    raw=(p/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
    d=pd.read_csv(io.BytesIO(raw))
    a=d[d["Order.1.2"]=="Chiroptera"].copy()
    assert len(a)==1162
    a["name"]=norm(a["Binomial.1.2"]);assert not a.name.duplicated().any()
    names=set(a.name)
    assert all(re.fullmatch(r"[a-z-]+_[a-z-]+",x) for x in names)
    (WORK/"bat_names.txt").write_text("\n".join(sorted(names))+"\n")
    # Geometry only from an exact tracked source raster.
    path="Data/Ranges/Current/"+str(a.iloc[0]["Binomial.1.2"])+".tif"
    expected=subprocess.check_output(["git","-C",str(p),"rev-parse","HEAD:"+path],text=True).strip()
    b=(p/path).read_bytes();assert blob(b)==expected
    with rasterio.MemoryFile(b) as mf:
        with mf.open() as ds:
            assert ds.crs.to_epsg()==6933 and ds.shape==(142,360)
            t=ds.transform;shape=ds.shape
            assert abs(t.a-96500)<1000 and abs(t.e+96500)<1000 and abs(t.b)<1e-8 and abs(t.d)<1e-8
    o["taxonomy_reference"]={"commit":PIN,"metadata_blob":"f2538374945f602f7c148d1a534be491895cd6e1","chiroptera_names":len(names),"grid_reference_blob":expected,"grid_shape":list(shape),"grid_transform":list(t),"crs":"EPSG:6933"}
    return names,t,shape
R_CODE=r'''
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
x <- readRDS(args[1])
stopifnot(is.data.frame(x), nrow(x)>=10000000, nrow(x)<=15000000)
nm <- names(x)
stopifnot(!anyDuplicated(tolower(nm)))
schema <- data.frame(field=nm, type=vapply(x,function(z)paste(class(z),collapse=";"),character(1)),
                     stringsAsFactors=FALSE)
write.csv(schema,file.path(args[3],"schema.csv"),row.names=FALSE)
getcol <- function(k,required=TRUE){
  ix <- which(tolower(nm)==tolower(k))
  if(length(ix)==0 && !required)return(NULL)
  stopifnot(length(ix)==1)
  x[[ix]]
}
norm <- function(s){ tolower(gsub("[[:space:]]+","_",trimws(as.character(s)))) }
names_bat <- readLines(args[2],warn=FALSE)
vn <- getcol("valid_name")
resolution <- getcol("resolution")
exact <- norm(vn) %in% names_bat
order <- getcol("order",FALSE)
taxon <- getcol("taxon",FALSE)
ord <- if(is.null(order)) rep(FALSE,nrow(x)) else tolower(trimws(as.character(order))) %in% "chiroptera"
# Taxon grouping can be coarse; do not infer order from a mammal label.
if(is.null(order) && !is.null(taxon))ord <- tolower(trimws(as.character(taxon))) %in% "chiroptera"
explicit <- !is.null(order) || (!is.null(taxon) && any(ord))
keep <- exact | ord
if(is.null(order))order <- rep(NA_character_,nrow(x))
if(is.null(taxon))taxon <- rep(NA_character_,nrow(x))
z <- data.frame(
  study=as.character(getcol("STUDY_ID")[keep]),
  sample=as.character(getcol("SAMPLE_DESC")[keep]),
  name=as.character(vn[keep]),resolution=as.character(resolution[keep]),
  taxon=as.character(taxon[keep]),order=as.character(order[keep]),
  year=getcol("YEAR")[keep],month=getcol("MONTH")[keep],day=getcol("DAY")[keep],
  lat=getcol("LATITUDE")[keep],lon=getcol("LONGITUDE")[keep],
  abundance=getcol("ABUNDANCE")[keep],biomass=getcol("BIOMASS")[keep],
  exact=exact[keep],explicit_chiroptera=ord[keep],stringsAsFactors=FALSE
)
write.csv(z,file.path(args[3],"bat_candidates.csv"),row.names=FALSE,na="")
stats <- data.frame(key=c("database_rows","database_columns","exact_match_rows","explicit_chiroptera_rows",
                          "explicit_order_or_chiroptera_taxon_available","candidate_rows"),
                    value=c(nrow(x),ncol(x),sum(exact),sum(ord),as.integer(explicit),sum(keep)))
write.csv(stats,file.path(args[3],"counts.csv"),row.names=FALSE)
'''
def count_metadata(p,o):
    d=pd.read_csv(p,low_memory=False,dtype="string",encoding="utf-8-sig")
    cols={str(c).strip().casefold():c for c in d.columns};assert len(cols)==len(d.columns)
    assert "study_id" in cols
    x=d.rename(columns={cols["study_id"]:"study"})
    x["study"]=x.study.str.strip()
    good=x.study.notna()&x.study.ne("")
    relevant=[k for k in ("realm","taxa","organisms","title","start_year","end_year","number_of_samples","number_lat_long","grain_size_text","area_sq_km","abundance_type","biomass_type","sample_desc_name","method","methods","sampling_method","sampling_effort","citation","doi","license") if k in cols]
    o["metadata"]={"rows":len(x),"columns":list(map(str,d.columns)),"unique_studies":int(x.loc[good,"study"].nunique()),"missing_study_rows":int((~good).sum()),"duplicate_study_rows":int(x.loc[good,"study"].duplicated(keep=False).sum()),
        "relevant_field_names":relevant,"nonmissing":{k:int(x[cols[k]].notna().sum()) for k in relevant}}
    return x,cols,relevant
def geometry(d,T,shape):
    out=d.copy()
    geo=np.isfinite(out.lat)&np.isfinite(out.lon)&out.lat.between(-90,90)&out.lon.between(-180,180)
    x=np.full(len(out),np.nan);y=x.copy()
    p=Transformer.from_crs(4326,6933,always_xy=True)
    x[geo],y[geo]=p.transform(out.lon[geo].to_numpy(),out.lat[geo].to_numpy())
    finite=np.isfinite(x)&np.isfinite(y)
    rr=np.full(len(out),-1,int);cc=rr.copy()
    rr[finite]=np.floor((y[finite]-T.f)/T.e).astype(int)
    cc[finite]=np.floor((x[finite]-T.c)/T.a).astype(int)
    inside=finite&(rr>=0)&(rr<shape[0])&(cc>=0)&(cc<shape[1])
    out["valid_coordinate"]=geo
    out["grid_inside"]=inside
    out["grid_row"]=rr;out["grid_col"]=cc
    inv=Transformer.from_crs(6933,4326,always_xy=True)
    edges=np.array(inv.transform(np.zeros(shape[0]+1),T.f+np.arange(shape[0]+1)*T.e)[1])
    whole=np.zeros(len(out),bool)
    whole[inside]=(np.maximum(edges[rr[inside]],edges[rr[inside]+1])<=51.6)&(np.minimum(edges[rr[inside]],edges[rr[inside]+1])>=-51.6)
    out["whole_gedi_domain"]=whole
    bx=np.full(len(out),-9999,int);by=bx.copy()
    bx[finite]=np.floor(x[finite]/200000).astype(int);by[finite]=np.floor(y[finite]/200000).astype(int)
    out["bx"]=bx;out["by"]=by
    reg=np.full(len(out),"other",dtype="U24")
    for k,(lo,hi,bot,top) in REGIONS.items():
        q=geo&(out.lon>=lo)&(out.lon<hi)&(out.lat>=bot)&(out.lat<top)
        assert np.all(reg[q]=="other")
        reg[q]=k
    out["region"]=reg
    return out
def summarize(d):
    sk=["study","sample"]
    # Events remain study-specific, never infer unsampled zero observations.
    unit=d.drop_duplicates(sk+["name"])
    counts=unit.groupby(sk,dropna=False).name.nunique()
    e=d.drop_duplicates(sk)
    valid=d[d.valid_coordinate]
    g=d[d.grid_inside]
    wing=d[d.complete_wing]
    wn=wing.drop_duplicates(sk+["name"]).groupby(sk,dropna=False).name.nunique()
    return {"records":len(d),"studies":int(d.study.nunique()),"species":int(d.name.nunique()),
       "wing_species":int(wing.name.nunique()),"events":len(counts),"events_ge3_species":int((counts>=3).sum()),
       "events_ge5_species":int((counts>=5).sum()),"events_ge3_wing_species":int((wn>=3).sum()),
       "events_ge5_wing_species":int((wn>=5).sum()),"valid_coordinate_records":len(valid),
       "distinct_reported_coordinates":len(valid[["lat","lon"]].drop_duplicates()),
       "native_cells":len(g[["grid_row","grid_col"]].drop_duplicates()),
       "blocks200":len(g[["bx","by"]].drop_duplicates()),
       "multi_event_locations":int((valid.drop_duplicates(sk+["lat","lon"]).groupby(["study","lat","lon"]).size()>=2).sum()),
       "abundance_nonmissing":int(d.abundance.notna().sum()),"abundance_positive":int((d.abundance>0).sum()),
       "abundance_zero":int((d.abundance==0).sum()),"biomass_nonmissing":int(d.biomass.notna().sum())}
def study_gate(d,meta,cols,relevant):
    out=[]
    for k,z in d.groupby("study",sort=True):
        a=summarize(z)
        a["study"]=str(k)
        a["metadata_rows"]=int((meta.study==k).sum())
        a["metadata_field_presence"]={c:bool(meta.loc[meta.study==k,cols[c]].notna().any()) for c in relevant}
        # Count repeated samples, not repeated species observations within a sample.
        cell_events=z.drop_duplicates(["study","sample","grid_row","grid_col"])
        nrep=int((cell_events.groupby(["grid_row","grid_col"]).size()>=2).sum())
        a["cells_with_multiple_events"]=nrep
        a["study_support_pass"]=bool(a["native_cells"]>=10 and a["blocks200"]>=3 and nrep>=10 and a["metadata_rows"]>=1)
        out.append(a)
    return out
def main():
    o={"status":"START","scope":"global bat assemblage source census; no ecological fit or actual height observation",
       "doi":"10.5281/zenodo.15222193","article_doi":"10.1111/geb.70003","sources":{},"cohorts":{}}
    save(o)
    try:
        names,T,shape=taxonomy(o)
        o["status"]="METADATA";save(o)
        p=fetch("metadata",o);meta,cols,relevant=count_metadata(p,o)
        o["status"]="OBSERVATIONS";save(o)
        p=fetch("observations",o)
        script=WORK/"read_biotime.R";script.write_text(R_CODE)
        o["status"]="READ_RDS";save(o)
        subprocess.run(["Rscript","--vanilla",str(script),str(p),str(WORK/"bat_names.txt"),str(WORK)],check=True,timeout=900)
        o["rds_schema"]=pd.read_csv(WORK/"schema.csv").to_dict("records")
        o["rds_counts"]={str(k):int(v) for k,v in pd.read_csv(WORK/"counts.csv").itertuples(index=False,name=None)}
        d=pd.read_csv(WORK/"bat_candidates.csv",dtype={"study":"string","sample":"string","name":"string","resolution":"string","taxon":"string","order":"string"},low_memory=False)
        assert len(d)==o["rds_counts"]["candidate_rows"]
        d["name"]=norm(d.name);d["study"]=d.study.str.strip()
        d["sample"]=d["sample"].str.strip()
        exact=d.name.isin(names)
        assert int(exact.sum())==o["rds_counts"]["exact_match_rows"]
        # No species assignment of unresolved taxa or uncertain taxonomy.
        res=d.resolution.str.strip().str.casefold()
        if exact.any():
            o["exact_match_resolution_counts"]={str(k):int(v) for k,v in res[exact].value_counts(dropna=False).items()}
        sp=exact&res.eq("species").fillna(False)
        o["candidate_taxonomy"]={"exact_names":int(d.loc[exact,"name"].nunique()),"species_resolution_rows":int(sp.sum()),
            "explicit_order_unmatched_rows":int((d.explicit_chiroptera&~exact).sum()),
            "explicit_order_unmatched_names":int(d.loc[d.explicit_chiroptera&~exact,"name"].nunique()),
            "resolution_rejected_exact_rows":int((exact&~sp).sum())}
        if sp.sum()==0:
            o["status"]="TAXONOMY_SUPPORT_STOP";save(o);print("V50_RESULT="+json.dumps(o,allow_nan=False));return
        d=d[sp].copy()
        d["year"]=pd.to_numeric(d.year,errors="coerce")
        for k in ("lat","lon","month","day","abundance","biomass"):d[k]=pd.to_numeric(d[k],errors="coerce")
        ok=d.study.notna()&d.study.ne("")&d["sample"].notna()&d["sample"].ne("")&d.year.notna()&(d.year==np.floor(d.year))&d.year.between(1800,2023)
        o["event_key_rejected_rows"]=int((~ok).sum())
        d=d[ok].copy()
        o["status"]="TRAITS";save(o)
        w=wing(o);d["complete_wing"]=d.name.isin(set(w.index))
        d=geometry(d,T,shape)
        keys=["study","sample"]
        e=d.groupby(keys,dropna=False).agg(years=("year","nunique"),latitudes=("lat",lambda x:x.nunique(dropna=False)),longitudes=("lon",lambda x:x.nunique(dropna=False)))
        bad=e[(e.years!=1)|(e.latitudes!=1)|(e.longitudes!=1)].index
        amb=pd.MultiIndex.from_frame(d[keys]).isin(bad)
        o["event_geometry_audit"]={"events":len(e),"multiple_year_events":int((e.years!=1).sum()),"multiple_latitude_events":int((e.latitudes!=1).sum()),"multiple_longitude_events":int((e.longitudes!=1).sum()),"ambiguous_events":len(bad),"ambiguous_rows":int(amb.sum())}
        o["all_exact_species_events_before_geometry_screen"]=summarize(d)
        d=d[~amb].copy()
        goodmeta=set(meta.study.dropna())
        o["exact_studies_without_metadata"]=int(d.loc[~d.study.isin(goodmeta),"study"].nunique())
        o["status"]="CENSUS";save(o)
        cohorts={"all_years":d,"2019_2023":d[d.year.between(2019,2023)],"2020_2022":d[d.year.between(2020,2022)],"boundary_years":d[d.year.isin([2019,2023])]}
        for k,z in cohorts.items():
            geo=z[z.whole_gedi_domain & z.study.isin(goodmeta)]
            study=study_gate(geo,meta,cols,relevant)
            r={}
            for rname,a in geo.groupby("region",sort=True):
                rr=study_gate(a,meta,cols,relevant)
                r[rname]={"summary":summarize(a),"studies_meeting_cell_block_repeat_gate":sum(s["study_support_pass"] for s in rr)}
            o["cohorts"][k]={"unrestricted":summarize(z),"nominal_GEDI_support":summarize(geo),
              "studies":study,"qualifying_studies":sum(s["study_support_pass"] for s in study),"regions":r}
            save(o)
        a=o["cohorts"]["2020_2022"]
        s=a["nominal_GEDI_support"]
        region_count=sum(v["studies_meeting_cell_block_repeat_gate"]>=3 for r,v in a["regions"].items() if r in REGIONS)
        o["candidate_gate"]={"wing_taxa_ge20":s["wing_species"]>=20,"studies_ge10":a["qualifying_studies"]>=10,"regions_ge3":region_count>=3,"blocks_ge30":s["blocks200"]>=30,"qualifying_regions":region_count}
        o["geographic_multistudy_candidate_pass"]=all(v for k,v in o["candidate_gate"].items() if k!="qualifying_regions")
        o["original_sdm_admitted"]=False
        o["status"]="COMPLETE";save(o)
        compact={**o,"cohorts":{k:{x:v for x,v in a.items() if x!="studies"} for k,a in o["cohorts"].items()}}
        print("V50_RESULT="+json.dumps(compact,allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
