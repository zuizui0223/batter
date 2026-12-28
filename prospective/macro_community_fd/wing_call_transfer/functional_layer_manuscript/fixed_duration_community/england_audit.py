#!/usr/bin/env python3
"""Public bounding-box support, no reverse geocoding or exported site coordinates."""
import argparse,io,json,math,sys
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
import pandas as pd
from pyproj import Transformer
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"gbif_event_community"))
import event_admission as a
import additional_sources as src

BOX=["boundingBox_SW_x_coordinate","boundingBox_SW_y_coordinate","boundingBox_NE_x_coordinate","boundingBox_NE_y_coordinate"]
KEY=["locationID","siteNumber","startDate","endDate"]
FIX=["monitoringPointNights","samplingProtocol","organismQuantityType","SRS"]+BOX
SHA="8556647d60d288a3e98a872afd9a5623f5c6a0d09fae84388e81b2fb47b61bd7"
def geom(v):
    e,n,E,N=v
    if not np.isfinite(v).all() or e>=E or n>=N:return None,None,False
    t=Transformer.from_crs(27700,6933,always_xy=True);l=Transformer.from_crs(27700,4326,always_xy=True)
    x,y,X,Y=t.transform_bounds(e,n,E,N,densify_pts=21)
    _,lat,_,LAT=l.transform_bounds(e,n,E,N,densify_pts=21)
    if not np.isfinite([x,y,X,Y,lat,LAT]).all():return None,None,False
    domain=lat>=-51.599 and LAT<=51.599
    # Include conservative guard and entire publicly released possible-location rectangle.
    x-=100;y-=100;X+=100;Y+=100
    bx,Bx=math.floor(x/12000),math.floor(X/12000)
    by,By=math.floor(y/12000),math.floor(Y/12000)
    block=(by,bx) if bx==Bx and by==By else None
    i,I=math.floor((7348382-Y)/96514.95774647887),math.floor((7348382-y)/96514.95774647887)
    j,J=math.floor((x+17367529)/96486.27222222222),math.floor((X+17367529)/96486.27222222222)
    cell=i*360+j if i==I and j==J and 0<=i<142 and 0<=j<360 else None
    return block,cell,domain
def main():
    p=argparse.ArgumentParser()
    for k in ["metadata","environment","out"]:p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args();args.out.mkdir(exist_ok=True,parents=True);r={"status":"START"}
    try:
        refs=a.source_meta(args);pos=refs[1];eligible=refs[-1];s=src.get_session();u,name=src.england(s,r)
        b=src.retrieve(s,u);a.need(a.sha(b)==SHA,"pinned CSV digest")
        d=pd.read_csv(io.BytesIO(b),dtype={"locationID":str,"siteNumber":str,"taxonID":str})
        a.need(len(d)==1813 and d.locationID.nunique()==289 and d.siteNumber.nunique()==310 and d.taxonID.nunique()==11,"source census replay")
        a.need(not d.occurrenceID.duplicated().any() and not d[KEY+FIX].isna().any().any(),"missing/duplicate metadata")
        r.update(rows=len(d),sha256=SHA,location_groups=d.locationID.nunique(),site_numbers=d.siteNumber.nunique(),taxon_ids=d.taxonID.nunique(),
           quantity_types=d.organismQuantityType.value_counts().to_dict(),SRS=d.SRS.value_counts().to_dict(),protocols=d.samplingProtocol.value_counts().to_dict())
        d["lo"]=pd.to_datetime(d.startDate,errors="raise").dt.date;d["hi"]=pd.to_datetime(d.endDate,errors="raise").dt.date
        d["quantity"]=pd.to_numeric(d.organismQuantity,errors="coerce")
        a.need(np.isfinite(d.quantity).all() and (d.quantity>=0).all(),"quantity range")
        d["name"]=d.scientificName.map(a.norm);d["exact"]=d.name.isin(pos)
        r["taxon_label_counts"]=[{"name":str(k),"rows":int(v),"exact_mapped":bool(k in pos)} for k,v in d.name.value_counts().items()]
        r["positive_rows"]=int((d.quantity>0).sum());r["zero_rows"]=int((d.quantity==0).sum())
        r["site_number_multiple_location_groups"]=int((d.groupby("siteNumber").locationID.nunique()>1).sum())
        r["location_group_multiple_site_numbers"]=int((d.groupby("locationID").siteNumber.nunique()>1).sum())
        attr=Counter();candidates=defaultdict(list);groupdata={};sites_by_year=defaultdict(set);geoms=[];row_nights=[]
        for key,g in d.groupby(KEY,sort=True):
            attr["survey_units"]+=1;v=g.iloc[0];lo=v.lo;hi=v.hi
            sites_by_year[lo.year].add(v.locationID)
            if any(g[k].nunique(dropna=False)!=1 for k in FIX):attr["metadata_conflict"]+=1;continue
            if g.taxonID.duplicated().any():attr["duplicate_taxon_rows"]+=1;continue
            if not a.START<=lo<=hi<=a.END:attr["outside_period"]+=1;continue
            attr["period_units"]+=1
            if lo.year!=hi.year or (lo.month-1)//3!=(hi.month-1)//3:attr["cross_quarter"]+=1;continue
            effort=a.num(v.monitoringPointNights)
            if effort is None or effort<=0 or not effort.is_integer():attr["effort_stop"]+=1;continue
            srs=str(v.SRS).strip().lower()
            if srs not in ("epsg:27700","27700","http://www.opengis.net/def/crs/epsg/0/27700","https://www.opengis.net/def/crs/epsg/0/27700","osgb 1936 / british national grid"):
                attr["SRS_stop"]+=1;continue
            box=v[BOX].to_numpy(float)
            block,cell,domain=geom(box)
            attr["metadata_eligible_units"]+=1;attr["period_bbox_GEDI_domain"]+=int(domain);attr["period_bbox_single_12km"]+=int(domain and block is not None);attr["period_bbox_eligible_coarse"]+=int(domain and cell in eligible)
            geoms.append([box[2]-box[0],box[3]-box[1]]);row_nights.append(effort)
            k=(v.locationID,lo.year,(lo.month-1)//3+1,effort,v.samplingProtocol)
            candidates[k].append((lo,hi,a.sha(str(key).encode()),key,block,cell,domain))
            groupdata[key]=g
        selected=[];summaries=defaultdict(list);spp=set();sites=set()
        for k,vs in candidates.items():
            x=min(vs,key=lambda x:(x[0],x[1],x[2]));selected.append(x)
            g=groupdata[x[3]];q=g[g.quantity>0];n=q.taxonID.nunique();sp=set(q.loc[q.exact,"name"])
            attr["selected_surveys"]+=1
            if not n:attr["selected_no_positive"]+=1;continue
            if len(sp)<3:attr["lt3_mapped"]+=1;continue
            if q.loc[q.exact,"taxonID"].nunique()/n<.8:attr["lt80pct_mapped"]+=1;continue
            attr["eligible_species_surveys"]+=1;spp.update(sp);sites.add(k[0])
            if not x[6]:attr["outside_GEDI_domain"]+=1;continue
            if x[4] is None:attr["bbox_crosses_12km_block"]+=1;continue
            attr["native_geometry_eligible_surveys"]+=1
            summaries[k[1:]].append((k[0],x[4],x[5],sp))
        out=[]
        for k,v in sorted(summaries.items()):
            y,q,e,p=k;good=[x for x in v if x[2] in eligible]
            n=len({x[0] for x in v});blocks=len({x[1] for x in v})
            out.append({"year":y,"quarter":q,"monitoring_point_nights":e,"protocol":p,"location_groups":n,"blocks12":blocks,
              "mapped_taxa":len(set().union(*(x[3] for x in v))),"coarse_matched_locations":len({x[0] for x in good}),"coarse_cells":len({x[2] for x in good}),
              "native_candidate":bool(n>=5 and blocks>=3),"coarse_candidate":bool(len({x[0] for x in good})>=5 and len({x[1] for x in good})>=3 and len({x[2] for x in good})>=2)})
        r.update(status="COMPLETE",locations_by_start_year={str(y):len(x) for y,x in sites_by_year.items()},attrition=dict(attr),selected_mapped_species=len(spp),selected_eligible_location_groups=len(sites),
            bbox_side_lengths_m_quantiles=np.quantile(geoms,[0,.5,1],axis=0).tolist() if geoms else None,period_point_nights_quantiles=np.quantile(row_nights,[0,.25,.5,.75,1]).tolist() if row_nights else None,
            strata=out,native_candidate_strata=sum(x["native_candidate"] for x in out),coarse_candidate_strata=sum(x["coarse_candidate"] for x in out),
            limitation="Presence/activity and published location groups, not true independent sites, continuous flight height or full survey absences. No site coordinates exported.")
    except Exception as e:
        r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__)
        if isinstance(e,ValueError):r["reason"]=str(e)[:160]
    a.write(r,args.out/"england_result.json");print("ENGLAND_RESULT "+json.dumps(r,allow_nan=False,default=str,separators=(",",":")),flush=True)
if __name__=="__main__":main()
