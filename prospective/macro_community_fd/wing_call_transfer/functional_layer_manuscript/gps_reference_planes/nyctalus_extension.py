#!/usr/bin/env python3
"""Fourth contemporary source: original coordinate and coverage gate, same fixed partial model."""
import argparse,csv,io,json
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from pyproj import Transformer
import wall_to_wall as wall
import arcgis_wall_to_wall as arc
import source_preflight as pre
import partial_response as part

HERE=Path(__file__).resolve().parent
def source(report):
    s=next(x for x in json.loads((HERE/"sources.json").read_text())["sources"] if x["id"]=="nyctalus_noctula")
    raw=wall.get(s["url"],120)
    wall.need(wall.sha(raw)==s["hash"]["sha256"],"raw source SHA")
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""))
    fields={pre.norm(k):k for k in reader.fieldnames}
    needed=["longitude","latitude","x","y","height","utc","bat_id","trackid"]
    wall.need(all(k in fields for k in needed),"source columns")
    tr=Transformer.from_crs(4326,25833,always_xy=True)
    def val(r,k):return r.get(fields.get(pre.norm(k),""),"") or ""
    by=defaultdict(list);counts=Counter();allxy=[];allproj=[]
    years=Counter()
    for r in reader:
        counts["raw"]+=1
        if val(r,"visible").strip().lower() in pre.FALSE or any(val(r,k).strip().lower() in pre.TRUE for k in ("algorithm-marked-outlier","manually-marked-outlier","import-marked-outlier")):
            counts["flag_excluded"]+=1;continue
        x,y,px,py=(pre.number(val(r,k)) for k in ("longitude","latitude","x","y"))
        t=pre.time(val(r,"utc"));iid=val(r,"bat_id").strip();track=val(r,"trackid").strip();z=val(r,"height")
        if t is None or not pre.present(iid) or not pre.present(track) or not pre.present(z) or any(v is None for v in (x,y,px,py)):
            counts["missing_required"]+=1;continue
        wall.need(-180<=x<=180 and -90<=y<=90 and t.year in (2019,2020),"source domain")
        allxy.append([x,y]);allproj.append([px,py]);years[t.year]+=1
        by[(iid,track)].append((t,x,y,z))
    wall.need(counts["raw"]==8129,"raw row count")
    a=np.array(allxy);b=np.array(allproj);px,py=tr.transform(a[:,0],a[:,1])
    d=np.linalg.norm(np.column_stack([px,py])-b,axis=1)
    report.update(raw_sha256=wall.sha(raw),source_rows=dict(counts),source_years=dict(years),coordinate_check={"n":len(d),"median_m":float(np.median(d)),"max_m":float(d.max()),"EPSG":25833},
        source_individuals=len(set(i for i,t in by)),tracks=len(by),numeric_height_values_parsed=False)
    wall.need(np.median(d)<=10 and d.max()<=50,"coordinate agreement gate")
    xy=[];z=[];ids=[]
    for (iid,track),seq in by.items():
        seq.sort();dup=Counter(r[0] for r in seq);k=0
        while k+1<len(seq):
            a,b=seq[k:k+2];dt=(b[0]-a[0]).total_seconds()
            if dup[a[0]]==dup[b[0]]==1 and 0<dt<=1800 and 2<=pre.distance(a[1:3],b[1:3])/dt<=60:
                xy.extend([a[1:3],b[1:3]]);z.extend([a[3],b[3]]);ids.append(iid);k+=2
            else:k+=1
    xy=np.array(xy,float);ids=np.array(ids)
    report.update(candidate_pairs=len(ids),candidate_individuals=len(set(ids)),individuals_with_20_candidate_pairs=sum(n>=20 for n in Counter(ids).values()),outside_GEDI_latitude_endpoints=int((np.abs(xy[:,1])>51.6).sum()) if len(xy) else 0)
    wall.need(len(ids)>=100 and sum(n>=20 for n in Counter(ids).values())>=3,"movement support")
    return xy,z,ids
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    report={"panel":"nyctalus_noctula","status":"START","analyses":[],"numeric_height_values_parsed":False}
    try:
        part.selftest()
        xy,zraw,ids=source(report)
        C=wall.raster_join(xy,"C",report);G=wall.raster_join(xy,"G",report)
        common=(np.isfinite(C[:,0])&np.isfinite(G[:,0])).reshape(-1,2).all(1)
        forest=(C[:,0]>=5).reshape(-1,2).all(1)
        support=common&forest
        report.update(valid_surface_pairs=int(common.sum()),surface_coverage=float(common.mean()),forest_pairs=int(support.sum()),forest_individuals_20=sum(n>=20 for n in Counter(ids[support]).values()))
        if common.mean()<.8:report["status"]="SURFACE_SUPPORT_STOP"
        elif support.sum()<100 or sum(n>=20 for n in Counter(ids[support]).values())<3:report["status"]="FOREST_SUPPORT_STOP"
        else:
            N08=wall.geoid(xy,"us_nga_egm08_25.tif",report);N96=wall.geoid(xy,"us_nga_egm96_15.tif",report)
            Z=np.array([pre.number(z) if pre.number(z) is not None else np.nan for z in zraw]);report["numeric_height_values_parsed"]=True
            diff=lambda z:z.reshape(-1,2)[:,1]-z.reshape(-1,2)[:,0]
            for label,j,z in [("native_forest",0,Z),("neighborhood_forest",1,Z),("EGM96_assumed_native_forest",0,Z+N96-N08)]:
                X=np.column_stack([diff(G[:,j]),diff(C[:,j])]);y=diff(z)
                m=part.eligible_mask(X,y,ids,forest)
                if m.sum()<100 or len(set(ids[m]))<3:
                    report["analyses"].append({"setting":label,"status":"SUPPORT_STOP","pairs":int(m.sum()),"individuals":len(set(ids[m]))});continue
                check=wall.stats(y,X[:,0],X[:,1],ids,forest&np.isfinite(y)&np.isfinite(X).all(1),label)
                pred=part.predict(X[m],np.array([1.]),np.array([1.,1.]))[:,:3]
                score=part.wt(ids[m])@np.abs(pred-y[m,None])
                err=float(np.max(np.abs(score-np.array([check["MAE"][k] for k in ["absolute","ground","canopy"]]))))
                wall.need(err<1e-8,"fixed-score replay")
                r=part.analyze(X[m],y[m],ids[m],xy.reshape(-1,2,2)[m],label);r["fixed_score_replay_error"]=err
                report["analyses"].append(r)
            report["status"]="EXTENSION_EVALUATED"
    except Exception as e:
        report.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__)
        if isinstance(e,ValueError):report["reason"]=str(e)[:150]
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("NYCTALUS_RESULT "+json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
