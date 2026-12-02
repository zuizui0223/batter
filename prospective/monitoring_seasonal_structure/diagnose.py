"""Support and environmental coverage audit; no ecological model."""
import json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import run as v
OUT=Path("monitoring_support_diagnosis");OUT.mkdir(exist_ok=True)
R={"status":"START","design":"b0ca0883b2764eb84f308e2aa08dd1bb9973261e"}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda a:a.item() if isinstance(a,np.generic) else str(a))+"\n")
    print("SUPPORT_DIAGNOSIS",R["status"],flush=True)
def stage(s,d):
    g=s[s.detId.isin(d.id)&s.month.isin([5,6,8,9])].merge(d[["id","siteId","source"]],left_on="detId",right_on="id",validate="many_to_one")
    g["phase"]=np.where(g.month.isin([5,6]),"E","L")
    a=[]
    for source,t in g.groupby("source"):
        keys=["detId","name","year"]
        x=t.groupby(keys).phase.nunique();ok=x[x==2].reset_index()[keys]
        z=t.merge(ok,on=keys,validate="many_to_one")
        a.append({"source":str(source),"species_month_rows":len(t),"detectors":t.detId.nunique(),"sites":t.siteId.nunique(),"matched_detector_species_years":len(ok),"matched_detectors":z.detId.nunique(),"matched_sites":z.siteId.nunique(),"matched_taxa":z.name.nunique()})
    return a
def main():
    d,s=v.source();A,E,t=v.inputs();joined=v.landscape(d,A,E)
    R["source"]=v.R["source_census"];R["landscape"]=v.R["landscape_support"]
    reg=d[d.lon.between(-170,-50)&d.lat.between(15,51.6)&d.micHt.gt(0)&d.micHt.le(5)&d.siteId.notna()&d.source.isin(["batamp","nabat"])&d.countType.isin(["a","p"])&d.dataset.ne("")]
    exact=s[s.name.str.fullmatch(r"[a-z]+_[a-z-]+")]
    date=exact[exact.year.between(2019,2022)]
    tr=date[date.name.isin(t.index)]
    effort=tr[tr.detectorNights.ge(5)]
    R["stages"]={k:stage(z,b) for k,z,b in [("historical_exact",exact,d),("2019_22",date,d),("regional_metadata",date,reg),("trait_roster",tr,reg),("reported_nights_ge5",effort,reg),("landscape_join",effort,joined)]}
    p=v.cohort(s,joined,t,"primary");v.need(len(p)==31 and p.siteId.nunique()==5,"seasonal support replay")
    R["final_dedup"]=v.support(p)
    rows=[]
    for lab,b in [("regional",reg),("forest_landscape",joined)]:
        for label,a in [("all_exact",date[date.detectorNights.ge(5)]),("trait",effort)]:
            g=a[a.detId.isin(b.id)].merge(b[["id","siteId","source"]],left_on="detId",right_on="id",validate="many_to_one")
            for (source,year,month),q in g.groupby(["source","year","month"]):
                rows.append({"spatial_support":lab,"taxon_roster":label,"source":source,"year":int(year),"month":int(month),"rows":len(q),"detectors":q.detId.nunique(),"sites":q.siteId.nunique(),"detector_month_max_reported_nights_sum":int(q.groupby("detId").detectorNights.max().sum())})
    pd.DataFrame(rows).to_csv(OUT/"calendar_support.csv",index=False)
    R["calendar_rows"]=len(rows)
    i=A["regions"].tolist().index("North_America");ix=A["region"]==i
    e=pd.DataFrame(E["values"][ix],columns=["height","pavd","bio1","bio4","bio5","bio6","bio12","bio15","cover","logPAI","abs_lat"])
    e["tr"]=A["row"][ix]//8;e["tc"]=A["col"][ix]//8
    g=e.groupby(["tr","tc"]);a=g.mean().join(g.size().rename("forest_cells")).reset_index()
    a=a[a.forest_cells>=8].copy();a["tile"]=[f"{r}:{c}" for r,c in zip(a.tr,a.tc)];a["block"]=[f"{r//5}:{c//5}" for r,c in zip(a.tr,a.tc)]
    v.need(len(a)==713,"landscape frame")
    x=effort[effort.month.between(5,9)&effort.detId.isin(joined.id)].merge(joined[["id","source","tile","siteId"]],left_on="detId",right_on="id",validate="many_to_one")
    sets={s:set(q.tile) for s,q in x.groupby("source")}
    R["coverage"]={"available_tiles":len(a),"available_blocks":a.block.nunique(),"sampled_tiles_union":len(set.union(*sets.values())),"sampled_tiles_both":len(set.intersection(*sets.values())),"systems":{}}
    for source,ss in sets.items():
        f=a.copy();f["sampled"]=f.tile.isin(ss)
        cols=["height","pavd","cover","logPAI"];dif=[]
        for k,q in f.groupby("block"):
            if q.sampled.any() and (~q.sampled).any():
                dif.append(q.loc[q.sampled,cols].mean().to_numpy()-q.loc[~q.sampled,cols].mean().to_numpy())
        d0=np.asarray(dif);mean=d0.mean(0) if len(d0) else None
        omit=(d0.sum(0)-d0)/(len(d0)-1) if len(d0)>1 else None
        q=x[x.source==source]
        R["coverage"]["systems"][source]={"sampled_tiles":len(ss),"sampled_blocks":f.loc[f.sampled,"block"].nunique(),"sites":q.siteId.nunique(),"detectors":q.detId.nunique(),"mixed_blocks":len(d0),"mean_sampled_minus_unsampled":dict(zip(cols,mean.tolist())) if mean is not None else None,"omit_one_block_range":{c:[float(omit[:,j].min()),float(omit[:,j].max())] for j,c in enumerate(cols)} if omit is not None else None}
    R["status"]="COMPLETE_OBSERVATION_SUPPORT_ONLY";save()
if __name__=="__main__":
    save()
    try:main()
    except Exception as e:
        R.update(status="STOP",error_type=type(e).__name__,validation=str(e)[:200] if isinstance(e,(ValueError,AssertionError)) else None);save();raise
