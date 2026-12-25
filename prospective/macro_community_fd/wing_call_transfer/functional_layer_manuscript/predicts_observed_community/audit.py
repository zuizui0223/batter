#!/usr/bin/env python3
"""PREDICTS source-support audit, no inference and no raw-site export."""
import argparse,hashlib,io,json,re,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer

EXPECTED={2016:3278056,2022:1040752}
REQUIRED=["Order","Source_ID","Reference","SS","SSBS","Country","Taxon_number","Taxon_name_entered","Rank","Best_guess_binomial","Measurement","Diversity_metric_type","Diversity_metric","Diversity_metric_unit","Sampling_method","Sampling_effort","Sampling_effort_unit","Predominant_land_use","Latitude","Longitude","Sample_start_earliest","Sample_end_latest","Sample_midpoint"]
def sha(b):return hashlib.sha256(b).hexdigest()
def need(x,m):
    if not x:raise ValueError(m)
def norm(s):return re.sub(r"\s+","_",str(s).strip().lower())
def write(o,p):p.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
def main(a):
    out=a.out; r=json.loads((out/"download.json").read_text())
    o={"release":a.release,"status":"START","download_receipt":r}
    try:
        need(r["status"]=="EXTRACT_COMPLETE" and r["rows"]==EXPECTED[a.release],"source extraction status/count")
        need(sha(a.data.read_bytes())==r["bat_extract_sha256"],"extract hash")
        d=pd.read_csv(a.data,dtype=str,keep_default_na=False)
        need(len(d)==r["bat_rows"] and d.Order.str.strip().str.lower().eq("chiroptera").all(),"order/count")
        o["columns"]=list(d.columns)
        o["missing_required"]=[k for k in REQUIRED if k not in d]
        need(not o["missing_required"],"required source columns")
        # Audit actual schema against official descriptions; no inferred effort or taxon fields.
        dic=pd.read_csv(out/"column_dictionary.csv",dtype=str,keep_default_na=False)
        o["dictionary_columns"]=list(dic.columns)
        o["undocumented_fields"]=[k for k in REQUIRED if not dic.apply(lambda x:x.str.strip().eq(k)).any().any()]
        # Schema semantics also documented in official predictsr vignette and PREDICTS tutorials.
        m=a.metadata.read_bytes()
        need(hashlib.sha1(b"blob "+str(len(m)).encode()+b"\0"+m).hexdigest()=="f2538374945f602f7c148d1a534be491895cd6e1","PHYLACINE metadata hash")
        t=pd.read_csv(io.BytesIO(m));t=t[(t["Order.1.2"]=="Chiroptera")&(t["Number.Cells.Current.Range"]>0)]
        names=set(t["Binomial.1.2"].str.lower())
        need(len(names)==1141,"mapped bat roster")
        raw=a.environment.read_bytes()
        need(sha(raw)=="e2f8ff743ee52ae7c5fd300e84174f7713725345e7121eb0f3357f22d21bc114","environment archive hash")
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            need(z.testzip() is None,"environment CRC")
            b=z.read("all_eligible_cells.csv");need(sha(b)=="6b16187cd6e7c0fa725f67e8c95b4beeb3db8f1f1b08f1fe412fbd932b800f8d","environment member hash")
        env=pd.read_csv(io.BytesIO(b));need(len(env)==3038 and not env.cell.duplicated().any(),"environment cells")
        elig=set(env.cell)
        d["name"]=d.Best_guess_binomial.map(norm)
        d["exact"]=d.Rank.str.lower().isin(["species","infraspecies"])&d.name.isin(names)
        meas=pd.to_numeric(d.Measurement,errors="coerce")
        d["positive"]=meas.gt(0)&np.isfinite(meas)
        d["zero"]=meas.eq(0)
        d["valid_measure"]=np.isfinite(meas)&meas.ge(0)
        d["effort"]=pd.to_numeric(d.Sampling_effort,errors="coerce")
        for k in ["Latitude","Longitude"]:d[k+"_num"]=pd.to_numeric(d[k],errors="coerce")
        d["valid_coord"]=d.Latitude_num.between(-90,90)&d.Longitude_num.between(-180,180)
        d["date_start"]=pd.to_datetime(d.Sample_start_earliest,errors="coerce")
        d["date_end"]=pd.to_datetime(d.Sample_end_latest,errors="coerce")
        d["date_mid"]=pd.to_datetime(d.Sample_midpoint,errors="coerce")
        d["dated"]=d.date_start.notna()&d.date_end.notna()&(d.date_end>=d.date_start)
        d["GEDI_time_overlap"]=d.dated&(d.date_start<=pd.Timestamp("2023-03-16"))&(d.date_end>=pd.Timestamp("2019-04-17"))
        d["valid_effort"]=np.isfinite(d.effort)&d.effort.gt(0)&d.Sampling_effort_unit.str.strip().ne("")
        o["census"]={"bat_rows":len(d),"positive_rows":int(d.positive.sum()),"zero_rows":int(d.zero.sum()),"missing_or_invalid_measurement":int((~d.valid_measure).sum()),
            "sources":d.Source_ID.nunique(),"reference_strings":d.Reference.nunique(),"studies":d.SS.nunique(),"site_ids":d.SSBS.nunique(),"countries":d.Country.nunique(),
            "positive_mapped_species":int(d.loc[d.positive&d.exact,"name"].nunique()),"mapped_species_all_rows":int(d.loc[d.exact,"name"].nunique()),
            "positive_exact_rows":int((d.positive&d.exact).sum()),"positive_unmatched_rows":int((d.positive&~d.exact).sum()),
            "valid_effort_rows":int(d.valid_effort.sum()),"valid_coordinate_rows":int(d.valid_coord.sum()),"dated_rows":int(d.dated.sum()),"GEDI_time_overlap_rows":int(d.GEDI_time_overlap.sum()),
            "rank_counts":d.Rank.value_counts().to_dict(),"methods":d.Sampling_method.value_counts().to_dict(),"metric_types":d.Diversity_metric_type.value_counts().to_dict(),"country_rows":d.Country.value_counts().to_dict(),
            "midpoint_range":[str(d.date_mid.min().date()) if d.date_mid.notna().any() else None,str(d.date_mid.max().date()) if d.date_mid.notna().any() else None]}
        need(d[["Source_ID","SS","SSBS","Taxon_number"]].apply(lambda x:x.str.strip().ne("")).all().all(),"empty source/study/site/taxon ID")
        need(d.groupby("SS").Source_ID.nunique().max()==1 and d.groupby("SSBS").SS.nunique().max()==1,"site nesting")
        # Taxon number identifies the taxon within study. Conflicting duplicate measurements stop site admission.
        dup=d.duplicated(["SS","SSBS","Taxon_number"],keep=False)
        o["duplicate_measurement_rows"]=int(dup.sum())
        sites=[];transform=Transformer.from_crs(4326,6933,always_xy=True)
        for sid,s in d.groupby("SSBS",sort=True):
            # Positives are not missing-as-zero. Compare exact and all positive taxa using source-local IDs.
            p=s[s.positive];n=p.Taxon_number.nunique();nmatch=p.loc[p.exact,"Taxon_number"].nunique()
            nsp=p.loc[p.exact,"name"].nunique()
            invariant=["Source_ID","SS","Country","Reference","Sampling_method","Sampling_effort_unit","Diversity_metric_type","Diversity_metric","Diversity_metric_unit","Predominant_land_use","Latitude_num","Longitude_num","effort"]
            consistent=all(s[k].nunique(dropna=False)==1 for k in invariant)
            u=s.iloc[0];cell=None
            if s.valid_coord.all() and s.Latitude_num.nunique()==s.Longitude_num.nunique()==1:
                x,y=transform.transform(u.Longitude_num,u.Latitude_num)
                row=int(np.floor((7348382-y)/96514.95774647887));col=int(np.floor((x+17367529)/96486.27222222222))
                if 0<=row<142 and 0<=col<360:cell=row*360+col
            support=bool(consistent and not dup.loc[s.index].any() and s.valid_measure.all() and s.valid_effort.all() and s.valid_coord.all()
                         and nsp>=3 and n>0 and nmatch/n>=.8 and u.Diversity_metric_type.lower() in ["abundance","occurrence"]
                         and all(str(u[k]).strip()!="" for k in ["Reference","Country","Sampling_method","Diversity_metric_unit","Predominant_land_use"])
                         and "unknown" not in u.Predominant_land_use.lower() and "cannot" not in u.Predominant_land_use.lower())
            sites.append({"source":u.Source_ID,"reference":u.Reference,"study":u.SS,"site":sid,"country":u.Country,"method":u.Sampling_method,"metric":u.Diversity_metric,
                          "type":u.Diversity_metric_type,"metric_unit":u.Diversity_metric_unit,"effort_unit":u.Sampling_effort_unit,"land_use":u.Predominant_land_use,
                          "effort":u.effort,"lat":u.Latitude_num,"lon":u.Longitude_num,"cell":cell,"environment_match":cell in elig,"support":support,
                          "positive_taxa":int(n),"mapped_positive_species":int(nsp),"mapped_fraction":nmatch/n if n else None,"time_overlap":bool(s.GEDI_time_overlap.all())})
        S=pd.DataFrame(sites);rows=[]
        for (source,study),q in S.groupby(["source","study"],sort=True):
            p=q[q.support]
            # Conservative constant method/metric/effort unit, one reported country per study.
            uniform=all(p[k].nunique()==1 for k in ["method","type","metric","metric_unit","effort_unit","country","reference"])
            distinct=int(p[["lat","lon"]].drop_duplicates().shape[0])
            lu=int(p.land_use.nunique())
            land_gate=bool(uniform and len(p)>=5 and distinct>=5 and lu>=2)
            em=p[p.environment_match];nc=int(em.cell.nunique())
            gedigate=bool(land_gate and len(em)>=5 and em[["lat","lon"]].drop_duplicates().shape[0]>=5 and em.land_use.nunique()>=2 and nc>=2)
            contemporaneous=em[em.time_overlap];timegate=bool(gedigate and len(contemporaneous)>=5 and contemporaneous[["lat","lon"]].drop_duplicates().shape[0]>=5 and contemporaneous.land_use.nunique()>=2 and contemporaneous.cell.nunique()>=2)
            # Aggregate only; no coordinates, per-site lists, or species-location data.
            rows.append({"release":a.release,"source":source,"reference":q.reference.iloc[0],"study":study,"countries":"|".join(sorted(set(q.country))),"sites":len(q),"sites_ge3_exact":int((q.mapped_positive_species>=3).sum()),
                         "eligible_sites":len(p),"distinct_eligible_locations":distinct,"land_use_categories":lu,"constant_method_metric_effort_unit":uniform,"land_use_admit":land_gate,
                         "eligible_env_sites":len(em),"eligible_env_cells":nc,"GEDI_admit":gedigate,"time_overlap_sites":len(contemporaneous),"contemporaneous_GEDI_admit":timegate})
        A=pd.DataFrame(rows)
        o["site_support"]={"sites":len(S),"positive_sites":int((S.positive_taxa>0).sum()),"ge3_mapped_species_sites":int((S.mapped_positive_species>=3).sum()),"source_eligible_sites":int(S.support.sum()),"source_eligible_and_env_match":int((S.support&S.environment_match).sum()),"all_env_matched_sites":int(S.environment_match.sum()),"time_overlap_sites":int(S.time_overlap.sum())}
        o["admission"]={}
        for k,v in [("land_use","land_use_admit"),("GEDI","GEDI_admit"),("contemporaneous_GEDI","contemporaneous_GEDI_admit")]:
            q=A[A[v]];col="eligible_sites" if k=="land_use" else "eligible_env_sites" if k=="GEDI" else "time_overlap_sites"
            count=int(q[col].sum());shares=q.groupby("reference")[col].sum()/max(count,1)
            ns=int(q.reference.nunique());nc=len(set("|".join(q.countries).split("|"))-{""})
            o["admission"][k]={"studies":len(q),"source_ids":int(q.source.nunique()),"reference_strings":ns,"countries":nc,"sites":count,"largest_reference_share":float(shares.max()) if len(shares) else None,
                              "within_release_gate":bool(ns>=5 and nc>=3 and len(shares)>0 and shares.max()<=.5)}
        A.to_csv(out/"study_support.csv",index=False)
        o["study_support_sha256"]=sha((out/"study_support.csv").read_bytes())
        # hashed composite keys permit cross-release overlap audit without exporting raw locations.
        keys={k:sorted({sha(str(v).encode()) for v in d[k]}) for k in ["Source_ID","SS","SSBS","Reference"]}
        keys["measurement_key"]=sorted({sha(json.dumps(v,ensure_ascii=False).encode()) for v in d[["SS","SSBS","Taxon_number"]].itertuples(index=False,name=None)})
        write(keys,out/"overlap_hashes.json")
        o["status"]="AUDITED"
        write(o,out/"audit.json")
        print("PREDICTS_AUDIT "+json.dumps(o,allow_nan=False,default=str),flush=True)
    except Exception as e:
        o.update(status="STOP",error_type=type(e).__name__,reason=str(e)[:180] if isinstance(e,ValueError) else None)
        write(o,out/"audit.json");raise
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--release",type=int,required=True)
    for k in ["data","metadata","environment","out"]:p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
