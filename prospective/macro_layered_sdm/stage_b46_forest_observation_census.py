import sys,pathlib,urllib.request,json,hashlib,base64,csv,io,collections,math
import numpy as np
out=pathlib.Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
tree="a68a2fca81407800855ea482f94104b425911232"
pins={"sites":("data/stripped_data/curation/sites.csv","92004cec07440762aa1182d9d5453a74f0388dd3"),"plots":("data/stripped_data/curation/plots.csv","e045c28885fde7cab99594bc4a6abfd259c27d87"),"joined":("data/stripped_data/analysis/data_joined.csv","7b9c5b7e2b5722c7f4891853dc4fbc2e83db6b4c")}
receipt={}
def gitsha(b):return hashlib.sha1(("blob "+str(len(b))+"\0").encode()+b).hexdigest()
def fetch(k,p,h):
 u="https://raw.githubusercontent.com/schefferslab/Vert-Strata-Meta/"+tree+"/"+p
 try:
  with urllib.request.urlopen(u,timeout=25) as f:b=f.read(2*1024*1024+1)
  assert gitsha(b)==h
 except Exception as e:
  receipt[k+"_raw_error"]=str(e);u="https://api.github.com/repos/schefferslab/Vert-Strata-Meta/git/blobs/"+h
  with urllib.request.urlopen(u,timeout=25) as f:j=json.load(f)
  assert j["sha"]==h and j["encoding"]=="base64"
  b=base64.b64decode(j["content"]);assert gitsha(b)==h
 assert len(b)<2*1024*1024
 receipt[k]={"url":u,"bytes":len(b),"git_blob":h,"sha256":hashlib.sha256(b).hexdigest()}
 (out/(k+".csv")).write_bytes(b)
 return list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
S=fetch("sites",*pins["sites"]);P=fetch("plots",*pins["plots"]);J=fetch("joined",*pins["joined"])
assert len(S)>0 and len(P)>0 and len(J)>0
sites=[r for r in S if r["taxa"]=="Bats"];ss={(r["study_id"],r["link"]):r for r in sites}
assert len(ss)==len(sites)
pbat=[r for r in P if (r["study_id"],r["link"]) in ss];jbat=[r for r in J if r["taxa"]=="Bats"]
by=collections.defaultdict(list)
for r in pbat:by[r["study_id"],r["link"]].append(r)
def val(s):
 try:
  x=float(s);return x if math.isfinite(x) else None
 except (ValueError,TypeError):return None
def positive(s):
 x=val(s);return x if x is not None and x>0 else None
def counter(a,k):return dict(collections.Counter(x[k] for x in a))
def union(intervals,H):
 iv=sorted((max(0,l),min(H,u)) for l,u in intervals if min(H,u)>max(0,l))
 groups=[]
 for a,b in iv:
  if groups and a<=groups[-1][1]:groups[-1][1]=max(groups[-1][1],b)
  else:groups.append([a,b])
 length=sum(b-a for a,b in groups)
 cuts=sorted(set([0,H]+[x for pair in iv for x in pair]));ref=sum(b-a for a,b in zip(cuts,cuts[1:]) if any(l<=(a+b)/2<=u for l,u in iv))
 assert abs(length-ref)<1e-10
 # Points are recorded separately, do not contribute interval length.
 gap=max([H] if not groups else [groups[0][0],H-groups[-1][1]]+[groups[i+1][0]-groups[i][1] for i in range(len(groups)-1)])
 return length/H,gap/H
def matrix(intervals,edges):
 A=[];omitted=0;touch=set()
 for l,u in intervals:
  a=max(l,float(edges[0]));b=min(u,float(edges[-1]))
  if l==u and edges[0]<=l<=edges[-1]:
   j=min(len(edges)-2,int(np.searchsorted(edges,l,side="right")-1))
   x=np.zeros(len(edges)-1);x[j]=1
  elif b>a:
   x=np.maximum(0,np.minimum(b,edges[1:])-np.maximum(a,edges[:-1]))
   assert abs(x.sum()-(b-a))<1e-10;x=x/x.sum()
  else:omitted+=1;continue
  assert abs(x.sum()-1)<1e-12 and (x>=0).all()
  touch.update(np.flatnonzero(x));A.append(x)
 if not A:return {"rows":0,"rank":0,"touched":0,"zero_columns":len(edges)-1,"omitted_intervals":omitted}
 A=np.asarray(A);rank=int(np.linalg.matrix_rank(A))
 assert rank<=min(len(A),len(touch))
 return {"rows":len(A),"rank":rank,"touched":len(touch),"zero_columns":len(edges)-1-len(touch),"omitted_intervals":omitted}
def run(correct=False):
 rows=[]
 for k,s in ss.items():
  rs=by[k];H=positive(s["canopy_height"]);d=collections.defaultdict(list)
  invalid=0
  for r in rs:
   l,u=val(r["min_strata_height"]),val(r["max_strata_height"])
   if l is None or u is None or l<0 or u<l:invalid+=1;continue
   a,b=l,u
   ef=positive(r["temporal_effort_at_each_height"]);unit=r["temporal_effort_unit"]
   if correct and k[0]=="Ingle_1993":
    if (a,b)==(0,3):ef=27
    if (a,b)==(10,20):a,b=3,16
   d[a,b].append((ef,unit,r["biodiversity_metric"]))
  intervals=sorted(d);q={"study":k[0],"link":k[1],"method":s["method"],"continent":s["continent"],"country":s["country"],"canopy":H,"rows":len(rs),"invalid_geometry_rows":invalid,"intervals":[list(v) for v in intervals],"distinct_intervals":len(intervals),"metric_counts":counter(rs,"biodiversity_metric"),"effort_conflict":False,"effort_complete":False}
  efforts=[]
  for i in intervals:
   es={(e,u) for e,u,m in d[i] if e is not None and u not in ["NA","","Unknown"]}
   if len(es)>1:q["effort_conflict"]=True
   efforts.append(next(iter(es)) if len(es)==1 else None)
  if efforts and all(x is not None for x in efforts) and len({x[1] for x in efforts})==1 and not q["effort_conflict"]:
   q["effort_complete"]=True;q["effort_ratio_max_min"]=max(x[0] for x in efforts)/min(x[0] for x in efforts)
   q["effort_unit"]=efforts[0][1];q["effort_values"]=[x[0] for x in efforts]
  if H is not None and len(intervals)>=2:
   cov,gap=union(intervals,H)
   r=matrix(intervals,np.linspace(0,H,17));a=matrix(intervals,np.arange(0,81,5))
   q.update(coverage=cov,max_gap=gap,relative=r,absolute=a,relative_null_dimension=16-r["rank"],outside_canopy=sum(l<0 or u>H for l,u in intervals),point_design=all(l==u for l,u in intervals),point_intervals=sum(l==u for l,u in intervals))
  rows.append(q)
 return rows
def aggregate(a):
 good=[r for r in a if "relative" in r]
 def stats(x):
  return {"min":float(np.min(x)),"median":float(np.median(x)),"max":float(np.max(x)),"mean":float(np.mean(x))} if len(x) else None
 return {"panels":len(a),"studies":len(set(r["study"] for r in a)),"geometry_panels":len(good),"geometry_studies":len(set(r["study"] for r in good)),"continents":counter(a,"continent"),"point_designs":sum(r["point_design"] for r in good),"outside_canopy_panels":sum(r["outside_canopy"]>0 for r in good),"intervals":stats([r["distinct_intervals"] for r in good]),"rank":stats([r["relative"]["rank"] for r in good]),"rank_counts":dict(collections.Counter(r["relative"]["rank"] for r in good)),"relative_null_dimension":stats([r["relative_null_dimension"] for r in good]),"relative_bins_touched":stats([r["relative"]["touched"] for r in good]),"absolute_bins_touched":stats([r["absolute"]["touched"] for r in good]),"coverage":stats([r["coverage"] for r in good]),"max_gap":stats([r["max_gap"] for r in good]),"effort_complete":sum(r["effort_complete"] for r in good),"effort_conflicts":sum(r["effort_conflict"] for r in good),"effort_ratio":stats([r["effort_ratio_max_min"] for r in good if r["effort_complete"]])}
rows=run();alt=run(True)
methods=sorted({r["method"] for r in rows})
report={"sources":receipt,"curation":{"all_sites":len(S),"all_plot_rows":len(P),"bat_sites":len(sites),"bat_studies":len(set(r["study_id"] for r in sites)),"bat_plot_rows":len(pbat),"bat_joined_rows":len(jbat),"methods":counter(sites,"method"),"continents":counter(sites,"continent"),"metrics":counter(pbat,"biodiversity_metric"),"missing_geometry_rows":sum(r["invalid_geometry_rows"] for r in rows),"sites_without_plot_rows":sum(not by[k] for k in ss),"species_column_present":any("species" in x.lower() or "taxon_name" in x.lower() for x in P[0]),"site_fields":list(S[0]),"plot_fields":list(P[0])},"method_summaries":{m:aggregate([r for r in rows if r["method"]==m]) for m in methods},"panels":rows,"ingle_sensitivity":{"original_curation":[r for r in rows if r["study"]=="Ingle_1993"],"original_methods":[r for r in alt if r["study"]=="Ingle_1993"],"mistnet_summary_original_methods":aggregate([r for r in alt if r["method"]=="Mist nets"])},"source_catalog":[{"study":r["study_id"],"link":r["link"],"method":r["method"],"country":r["country"],"continent":r["continent"],"doi":r["doi_link"],"reference":r["reference"],"canopy_height":r["canopy_height"]} for r in sites],"decision":"SOURCE_DESIGN_CENSUS_ONLY_NO_SPECIES_HEIGHT_CALIBRATION"}
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
print("B46_RESULT",json.dumps(report,allow_nan=False),flush=True)
