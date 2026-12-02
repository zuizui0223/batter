"""Pinned NPS relational and positive-file-night audit. No inferred zero nights."""
import csv,collections as C,datetime as dt,hashlib,io,json,math,re,subprocess,zipfile
from pathlib import Path
import numpy as np
import ijson
from decimal import Decimal
from pyproj import Geod
import pandas as pd
from pyproj import Transformer
import intake as v
OUT=Path("monitoring_night_reconciled");OUT.mkdir(exist_ok=True)
R={"status":"START","design":"d074a095805cfd4008a265f3e78bc8e932a2a60f","sources":{},"limits":["Classifier rows are not calls or individuals.","Manual label presence is not complete independent verification.","File-bearing nights are not a detector uptime denominator. No implicit zeros.","Spatial support is coarse landscape context, not positional accuracy or flight height."]}
SPECS=[
("midn","https://irma.nps.gov/DataStore/DownloadFile/636745?Reference=2271992",908894208,"c4331dbcb3d8a2e885325b17ea366bdbb30c91471f87a1b38afc2048b4901c00","tblDeploymentDetection1",2291972,"Folder","InFile","AutoID"),
("glca","https://irma.nps.gov/DataStore/DownloadFile/629924?Reference=2266883",670855168,"1fd56a21982bec68cf1f5998a3d242524c4ffc0982e1b0387d034be4c072418b","tblDeploymentDetection7",79599,"Path","Filename","SppAccp")]
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n");print("NIGHT_STAGE",R["status"],flush=True)
def need(x,m):
    if not x:raise ValueError(m)
def token(*a):
    h=hashlib.sha256()
    for x in a:
        b=str(x).encode();h.update(len(b).to_bytes(4,"little"));h.update(b)
    return h.hexdigest()[:32]
def date(s):
    s=(s or "").strip()
    for pat,fmt in [(r"^\d{4}-\d{2}-\d{2}(?:$|[ T])","%Y-%m-%d"),(r"^\d{1,2}/\d{1,2}/\d{4}(?:$| )","%m/%d/%Y")]:
        if re.match(pat,s):
            try:return dt.datetime.strptime(s.split()[0].split("T")[0],fmt).date()
            except ValueError:return None
    return None
def readnum(x):
    try:
        a=float(x);return a if math.isfinite(a) else None
    except (ValueError,TypeError):return None
def canon(x):return str(x or "").strip().casefold()
CURRENT=None
def normalized(x,k):
    if x is None:return ""
    s=str(x)
    if k in ["RecordingStartDate","RecordingStopDate","Night"]:
        d=date(s)
        return d.isoformat() if d else s
    if k.endswith("ID") or k in ["ID","Latitude","Longitude","Easting","Northing","MicrophoneHeightOffGround","NumFilesDownloaded","UTMZone"]:
        if re.fullmatch(r"[+-]?\d+(?:\.\d+)?",s):
            return str(Decimal(s).normalize())
    return s
def row_digest(h,r,cols):
    h.update(json.dumps([normalized(r.get(k),k) for k in cols],ensure_ascii=False,separators=(",",":")).encode("utf8")+b"\n")
def runrows(p,t,fn,cols):
    global CURRENT
    e=CURRENT.setdefault("export_audit",{}).setdefault(t,{"fields":cols})
    expected=int(subprocess.check_output(["mdb-count",str(p),t],stderr=subprocess.DEVNULL).decode().strip())
    e["mdb_count"]=expected
    q=subprocess.Popen(["mdb-export","-D","%Y-%m-%d","-T","%Y-%m-%d %H:%M:%S","-b","strip",str(p),t],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True,encoding="utf8",errors="strict")
    n=0;h=hashlib.sha256()
    try:
        it=csv.DictReader(q.stdout)
        need(it.fieldnames and len(set(it.fieldnames))==len(it.fieldnames) and set(cols)<=set(it.fieldnames),"CSV header")
        for row in it:
            need(None not in row and all(x is not None for x in row.values()),"malformed CSV")
            row_digest(h,row,cols);fn(row);n+=1
        need(q.wait()==0,"mdb export exit")
    finally:
        if q.poll() is None:q.kill();q.wait()
        e.update(csv_rows=n,difference=n-expected,csv_selected_digest=h.hexdigest())
        save()
    if n!=expected:
        q=subprocess.Popen(["mdb-json","-D","%Y-%m-%d","-T","%Y-%m-%d %H:%M:%S",str(p),t],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
        count=0;h2=hashlib.sha256()
        try:
            first=q.stdout.peek(64).lstrip()[:1]
            if first==b"[":
                rows=ijson.items(q.stdout,"item")
            else:
                rows=(json.loads(line) for line in q.stdout if line.strip())
            for r in rows:
                need(isinstance(r,dict),"JSON row")
                row_digest(h2,r,cols);count+=1
            need(q.wait()==0,"mdb-json exit")
        finally:
            if q.poll() is None:q.kill();q.wait()
            e.update(json_rows=count,json_selected_digest=h2.hexdigest(),independent_export_match=(count==n and h2.digest()==h.digest()))
            save()
        need(e["independent_export_match"],"reader disagreement "+t)
    return n
def table(p,t,cols):
    a=[]
    runrows(p,t,lambda r:a.append({k:r[k] for k in cols}),cols)
    return a
def pk(rows,k):
    need(all(r[k] for r in rows) and len(set(r[k] for r in rows))==len(rows),"PK "+k)
    return {r[k]:r for r in rows}
def fk(rows,col,parent):
    return {"rows":len(rows),"missing":sum(not x[col] for x in rows),"orphan":sum(bool(x[col]) and x[col] not in parent for x in rows),"matched":sum(x[col] in parent for x in rows)}
def pinned(path,zh,mem,mh):
    b=Path(path).read_bytes();need(hashlib.sha256(b).hexdigest()==zh,"input zip")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        need(z.testzip() is None,"input CRC");a=z.read(mem);need(hashlib.sha256(a).hexdigest()==mh,"input member")
    return a
def inputs():
    a=pinned("inputs/availability.zip","d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1","macro_fd_v51b_availability.npz","885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f")
    with np.load(io.BytesIO(a),allow_pickle=False) as z:A={k:z[k].copy() for k in z.files}
    need(hashlib.sha256(np.c_[A["row"],A["col"],A["region"]].astype("<i4").tobytes()).hexdigest()=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f","grid")
    i=A["regions"].tolist().index("North_America");q=A["region"]==i
    tiles=C.Counter(zip(A["row"][q]//8,A["col"][q]//8));tiles={k for k,n in tiles.items() if n>=8};need(len(tiles)==713,"forest tiles")
    b=pinned("inputs/traits.zip","f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b","macro_fd_v55b_predictions.csv","f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf")
    d=pd.read_csv(io.BytesIO(b));names=set(d.loc[(d.design=="primary24")&(d.cohort=="full"),"species"].str.replace("_"," ").str.lower());need(len(names)==122,"trait names")
    return A,tiles,names
def forest(points,datums,A,tiles,name):
    t=A["transform"];need(t[0]==12000 and t[4]==-12000,"transform")
    inv=Transformer.from_crs(6933,4326,always_xy=True)
    proj=Transformer.from_crs(4326,6933,always_xy=True)
    geod=Geod(ellps="WGS84")
    result={};reason=C.Counter();datum_counts=C.Counter();coord=C.Counter()
    bounds=(-79.35158,36.6330452,-75.98253,39.41037) if name=="midn" else (-112.159225,36.31635,-109.445053,38.9993935)
    def valid(lon,lat):
        return lon is not None and lat is not None and bounds[0]<=lon<=bounds[2] and bounds[1]<=lat<=bounds[3]
    for k,p in points.items():
        label=canon(datums.get(p["DatumID"],{}).get("Label"))
        datum_counts[label or "missing"]+=1
        z=re.sub(r"[^a-z0-9]","",label)
        crs=4326 if z in ["wgs84","wgs1984","worldgeodeticsystem1984"] else 4269 if z in ["nad83","nad1983","northamericandatum1983"] else None
        lat=readnum(p["Latitude"]);lon=readnum(p["Longitude"])
        ea=readnum(p["Easting"]);no=readnum(p["Northing"])
        for field,value in [("latitude",lat),("longitude",lon),("easting",ea),("northing",no)]:
            coord[field+"_numeric"]+=value is not None
        zm=re.fullmatch(r"(\d{1,2})(?:\.0+)?\s*[nN]?",str(p["UTMZone"]).strip())
        zone=int(zm.group(1)) if zm and 1<=int(zm.group(1))<=60 else None
        coord["explicit_north_zone"]+=zone is not None
        if crs is None:reason["unknown_datum"]+=1;continue
        ll=None;utm=None
        if valid(lon,lat):
            ll=Transformer.from_crs(crs,4326,always_xy=True).transform(lon,lat)
            if not valid(*ll):ll=None
        if zone is not None and ea is not None and no is not None and 100000<=ea<=900000 and 0<=no<=10000000:
            epsg=(32600 if crs==4326 else 26900)+zone
            try:
                xy=Transformer.from_crs(epsg,4326,always_xy=True).transform(ea,no)
                if valid(*xy):utm=xy
            except Exception:pass
        coord["valid_latlon"]+=ll is not None;coord["valid_utm"]+=utm is not None
        if ll and utm:
            coord["both_valid"]+=1
            if geod.inv(*ll,*utm)[2]>1000:reason["conflicting_representations"]+=1;continue
        chosen=ll or utm
        if chosen is None:reason["invalid_or_outside"]+=1;continue
        coord["used_latlon" if ll else "used_explicit_utm"]+=1
        x,y=proj.transform(*chosen);fx=(x-t[2])/96000;fy=(t[5]-y)/96000
        c=math.floor(fx);r=math.floor(fy)
        if min(fx%1,1-fx%1,fy%1,1-fy%1)*96000<15000:reason["edge_margin"]+=1;continue
        _,l1=inv.transform(0,t[5]-96000*r);_,l2=inv.transform(0,t[5]-96000*(r+1))
        if max(l1,l2)>51.6 or min(l1,l2)<-51.6:reason["latitude"]+=1;continue
        if (r,c) not in tiles:reason["no_forest_tile"]+=1;continue
        result[k]=(r,c);reason["joined"]+=1
    return result,{"datum_labels":dict(datum_counts),"coordinate_representation":dict(coord),"attrition":dict(reason),"joined_tiles":len(set(result.values()))}
def profile(path,spec,A,tiles,traits):
    name,url,n,digest,tab,expected,folder,filename,auto=spec
    global CURRENT
    e=R["sources"][name];CURRENT=e
    depcols=["ID","PointLocationID","AudioLoggerID","SpeciesGroupID","RecordingStartDate","RecordingStopDate","MicrophoneHeightOffGround","NumFilesDownloaded"]
    deps=pk(table(path,"tblDeployment",depcols),"ID")
    points=pk(table(path,"tblPointLocation",["ID","SiteID","DatumID","Latitude","Longitude","UTMZone","Easting","Northing"]),"ID")
    sites=pk(table(path,"tblSite",["ID","ParkCode"]),"ID")
    parks=pk(table(path,"tluPark",["ParkCode"]),"ParkCode")
    datums=pk(table(path,"tluDatum",["ID","Label"]),"ID")
    logger=pk(table(path,"tluAudioLogger",["ID"]),"ID")
    sg=pk(table(path,"tluSpeciesGroup",["ID"]),"ID")
    sw=table(path,"tblDeploymentSoftware",["ID","DeploymentID","SoftwareID","SpeciesIncludedInAnalysis"])
    pk(sw,"ID")
    software=pk(table(path,"tluSoftware",["ID","Label"]),"ID")
    taxa=table(path,"tluSpecies",["ID","Code","ScientificName"])
    pk(taxa,"ID")
    xref=table(path,"xrefSpeciesSpeciesGroup",["ID","SpeciesID","SpeciesGroupID"])
    pk(xref,"ID")
    e["keys"]={
      "deployment_point":fk(deps.values(),"PointLocationID",points),"point_site":fk(points.values(),"SiteID",sites),
      "site_park":fk(sites.values(),"ParkCode",parks),"point_datum":fk(points.values(),"DatumID",datums),
      "deployment_logger":fk(deps.values(),"AudioLoggerID",logger),"deployment_species_group":fk(deps.values(),"SpeciesGroupID",sg),
      "software_deployment":fk(sw,"DeploymentID",deps),"software_lookup":fk(sw,"SoftwareID",software),
      "species_group_species":fk(xref,"SpeciesID",{x["ID"]:x for x in taxa}),"species_group_group":fk(xref,"SpeciesGroupID",sg)}
    e["table_counts"]={"deployments":len(deps),"points":len(points),"sites":len(sites),"software":len(sw),"taxon_lookup":len(taxa)}
    e["software_metadata"]={"deployments_with_software":len({x["DeploymentID"] for x in sw if x["DeploymentID"] in deps}),"deployments_with_nonempty_species_included":len({x["DeploymentID"] for x in sw if x["DeploymentID"] in deps and x["SpeciesIncludedInAnalysis"].strip()}),"software_labels":dict(C.Counter(software.get(x["SoftwareID"],{}).get("Label","unmapped") for x in sw))}
    dates={};park={};site={};n_declared={};heights=[]
    for k,d in deps.items():
        a=date(d["RecordingStartDate"]);b=date(d["RecordingStopDate"])
        if a and b and a<=b and (b-a).days<=366:dates[k]=(a,b)
        p=points.get(d["PointLocationID"],{});s=p.get("SiteID");site[k]=s;park[k]=sites.get(s,{}).get("ParkCode","unmapped")
        n_declared[k]=readnum(d["NumFilesDownloaded"])
        h=readnum(d["MicrophoneHeightOffGround"])
        if h is not None:heights.append(h)
    e["deployment_metadata"]={"valid_recording_date_intervals":len(dates),"start_years":dict(C.Counter(str(x[0].year) for x in dates.values())),"declared_inclusive_calendar_days":sum((b-a).days+1 for a,b in dates.values()),"declared_files_nonmissing":sum(x is not None for x in n_declared.values()),"declared_files_sum":sum(x for x in n_declared.values() if x is not None),"positive_mic_height":sum(h>0 for h in heights),"parks":dict(C.Counter(park.values()))}
    loc,diag=forest(points,datums,A,tiles,name);e["forest_support"]=diag
    # A label maps only if every matching lookup record identifies the same exact binomial.
    aliases=C.defaultdict(set);taxset=set()
    for x in taxa:
        sp=canon(x["ScientificName"])
        if not re.fullmatch(r"[a-z]+ [a-z-]+",sp):sp=None
        if sp:taxset.add(sp)
        for key in {canon(x["ID"]),canon(x["Code"]),canon(x["ScientificName"])}-{""}:aliases[key].add(sp)
    labels={k:next(iter(s)) for k,s in aliases.items() if len(s)==1 and None not in s}
    roster=sorted(taxset);ix={x:i for i,x in enumerate(roster)}
    counts=C.Counter();labcounts={a:C.Counter() for a in [auto,"ManualIDSpp1","ManualIDSpp2"]};ids=set();files={}
    def scan(r):
        counts["rows"]+=1
        if not r["ID"]:counts["missing_pk"]+=1
        elif r["ID"] in ids:counts["duplicate_pk"]+=1
        else:ids.add(r["ID"])
        k=r["DeploymentID"]
        if k not in deps:
            counts["orphan_deployment" if k else "missing_deployment"]+=1;return
        counts["joined_deployment_rows"]+=1
        day=date(r["Night"]);dayint=day.toordinal() if day else 0
        counts["night_date_parsed" if day else "night_date_invalid_or_missing"]+=1
        a=b=0
        for col in labcounts:
            raw=canon(r[col]);sp=labels.get(raw)
            labcounts[col]["empty" if not raw else ("exact_binomial" if sp else "unmapped_or_nonbinomial")]+=1
            if sp:
                labcounts[col]["species:"+sp]+=1
                if col==auto:a|=1<<ix[sp]
                else:b|=1<<ix[sp]
        f=r[filename].strip()
        if not f:counts["missing_filename"]+=1;return
        # Exact path/name key, never export raw filename/path.
        h=token(k,r[folder].replace("\\","/"),f.replace("\\","/"))
        if h not in files:files[h]=[k,dayint,a,b,1]
        else:
            z=files[h];need(z[0]==k,"file collision")
            if z[1]!=dayint:z[1]=-1
            z[2]|=a;z[3]|=b;z[4]+=1
    R["status"]="SCAN_"+name;save()
    nread=runrows(path,tab,scan,["ID","DeploymentID","Night",folder,filename,auto,"ManualIDSpp1","ManualIDSpp2"]);need(nread==counts["rows"],"stationary row replay");e["prior_mdb_count"]=expected
    e["rows"]=dict(counts);e["label_fields"]={k:dict(x) for k,x in labcounts.items()}
    e["files"]={"unique_file_keys":len(files),"repeated_rows":sum(x[4]-1 for x in files.values()),"keys_with_multiple_rows":sum(x[4]>1 for x in files.values())}
    need(sum(x[4] for x in files.values())+counts["missing_filename"]+counts["orphan_deployment"]+counts["missing_deployment"]==nread,"file row accounting")
    nights={};species_nights={};fc=C.Counter();filedep=C.Counter()
    for k,day,a,b,mult in files.values():
        filedep[k]+=1
        fc["auto_species_files"]+=bool(a);fc["manual_species_files"]+=bool(b);fc["both_species_channels"]+=bool(a and b)
        fc["manual_multiple_species_files"]+=b.bit_count()>1;fc["auto_multiple_species_files"]+=a.bit_count()>1
        if a and b:fc["both_exact_label_set_agree"]+=a==b;fc["both_any_label_overlap"]+=bool(a&b)
        if day<=0:
            fc["multi_night_or_missing_conflict" if day<0 else "no_valid_night"]+=1;continue
        d=dt.date.fromordinal(day)
        if k not in dates:fc["unknown_declared_interval"]+=1
        elif not dates[k][0]<=d<=dates[k][1]:fc["outside_declared_interval"]+=1
        else:
            fc["inside_declared_interval"]+=1
            if dates[k][0]<d<dates[k][1]:fc["strict_interior_interval"]+=1
        q=(k,day);r=nights.setdefault(q,[0,0,0]);r[0]+=1;r[1]+=bool(a);r[2]+=bool(b)
        for ch,mask in [("auto",a),("manual",b)]:
            while mask:
                bit=mask&-mask;idx=bit.bit_length()-1;mask-=bit
                key=(k,day,ch,roster[idx]);species_nights[key]=species_nights.get(key,0)+1
    e["files"].update(fc)
    e["files"]["declared_file_counts_exact_match_deployments"]=sum(n_declared[k]==filedep[k] for k in deps if n_declared[k] is not None)
    e["files"]["deployments_with_file_keys"]=len(filedep)
    # Cache only dated, within-declared-interval rows with valid site/deployment linkage.
    accepted={(k,day) for k,day in nights if k in dates and dates[k][0]<=dt.date.fromordinal(day)<=dates[k][1] and site[k] in sites and park[k] in parks}
    e["night_support"]={"all_file_bearing_deployment_nights":len(nights),"inside_valid_joined_interval":len(accepted),"deployments":len({k for k,d in accepted}),"point_locations":len({deps[k]["PointLocationID"] for k,d in accepted}),"sites":len({site[k] for k,d in accepted}),"calendar_year_month_counts":dict(C.Counter(dt.date.fromordinal(d).strftime("%Y-%m") for k,d in accepted))}
    e["night_support"]["strict_interior_nights"]=sum(dates[k][0]<dt.date.fromordinal(day)<dates[k][1] for k,day in accepted)
    joined={(k,d) for k,d in accepted if deps[k]["PointLocationID"] in loc}
    e["forest_support"].update({"file_bearing_nights":len(joined),"deployments_with_nights":len({k for k,d in joined}),"point_locations_with_nights":len({deps[k]["PointLocationID"] for k,d in joined}),"sites_with_nights":len({site[k] for k,d in joined}),"all_night_points":e["night_support"]["point_locations"]})
    out=[];sout=[]
    for k,day in sorted(accepted):
        a,b,c=nights[k,day];d=dt.date.fromordinal(day);nid=token(name,k,day)
        out.append((name,token(name,k),token(name,site[k]),nid,d.year,d.month,a,b,c))
    for (k,day,ch,sp),n in sorted(species_nights.items()):
        if (k,day) in accepted:sout.append((name,token(name,k,day),ch,sp,n,int(sp in traits)))
    nd=pd.DataFrame(out,columns=["source","deployment","site","night","year","month","files","auto_label_files","manual_label_files"])
    sd=pd.DataFrame(sout,columns=["source","night","channel","species","file_incidences","trait_matched"])
    need(nd.night.is_unique and sd.night.isin(nd.night).all(),"cache keys")
    e["night_support"]["accepted_files"]=int(nd.files.sum())
    e["night_support"]["park_counts"]={p:{"deployment_nights":sum(park[k]==p for k,d in accepted),"points":len({deps[k]["PointLocationID"] for k,d in accepted if park[k]==p}),"deployments":len({k for k,d in accepted if park[k]==p})} for p in sorted({park[k] for k,d in accepted})}
    e["taxon_support"]={ch:{"species":int(q.species.nunique()),"matched_trait_species":int(q.loc[q.trait_matched==1,"species"].nunique()),"species_night_rows":len(q),"file_incidences":int(q.file_incidences.sum()),"nights_with_labels":int(q.night.nunique()),"forest_nights_with_labels":len(set(q.night)&{token(name,k,d) for k,d in joined}),"species_names":sorted(q.species.unique().tolist())} for ch,q in sd.groupby("channel")}
    nd.to_csv(OUT/(name+"_file_nights.csv.gz"),index=False,compression={"method":"gzip","mtime":0})
    sd.to_csv(OUT/(name+"_species_file_nights.csv.gz"),index=False,compression={"method":"gzip","mtime":0})
    e["status"]="COMPLETE_FILE_NIGHT_AUDIT";save()
def main():
    A,tiles,traits=inputs();used=0
    for spec in SPECS:
        name,url,n,digest,*_=spec;R["status"]="DOWNLOAD_"+name
        e=R["sources"][name]={"expected_bytes":n,"expected_sha256":digest,"status":"START"};save()
        p=v.TMP/(name+".accdb")
        try:
            with v.S.get(url,stream=True,timeout=(15,90)) as q:
                e["http"]=q.status_code;q.raise_for_status();need(int(q.headers.get("Content-Length",0))==n,"declared bytes")
                h=hashlib.sha256();count=0
                with p.open("wb") as f:
                    for b in q.iter_content(4*1024**2):
                        count+=len(b);used+=len(b);need(count<=n and used<=1579749376,"byte cap");h.update(b);f.write(b)
                need(count==n and h.hexdigest()==digest,"exact source bytes")
                e.update(bytes=count,sha256=h.hexdigest())
            profile(p,spec,A,tiles,traits)
        except Exception as x:
            e.update(status="STOP",error_type=type(x).__name__,validation=str(x)[:160] if isinstance(x,(ValueError,AssertionError,KeyError)) else None);save()
        finally:p.unlink(missing_ok=True)
    R["total_downloaded_bytes"]=used
    R["status"]="COMPLETE" if all(x["status"]=="COMPLETE_FILE_NIGHT_AUDIT" for x in R["sources"].values()) else "PARTIAL_STOP";save()
if __name__=="__main__":
    save()
    try:main()
    except Exception as x:R.update(status="STOP",error_type=type(x).__name__,validation=str(x)[:160] if isinstance(x,(ValueError,AssertionError,KeyError)) else None);save();raise
