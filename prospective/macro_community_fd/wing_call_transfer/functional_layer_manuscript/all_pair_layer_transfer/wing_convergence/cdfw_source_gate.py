"""Official CDFW public GIS archive source gate. No ecological fit."""
import csv, hashlib, json, math, pathlib, re, shutil, zipfile, tempfile
from collections import Counter
from urllib.parse import urlparse
import requests, pandas as pd, numpy as np, pyogrio

O=pathlib.Path("fd39w_source"); O.mkdir(exist_ok=True)
R={"protocol":"2be743f1e4e582c2a979ef683d3e0a9178913c69","sources":{},"ecological_fit":False}
BASE="https://filelib.wildlife.ca.gov/Public/BDB/GIS/BIOS/Public_Datasets/2800_2899/"
CAP=120*1024**2; UNPACK=400*1024**2
def save():
    (O/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
    print("FD39W_RECEIPT="+json.dumps(R,allow_nan=False),flush=True)
def download(id):
    p=O/(id+".zip"); d=R["sources"][id]={"url":BASE+id+".zip"}
    try:
        with requests.get(d["url"],stream=True,timeout=(15,60),allow_redirects=False,headers={"User-Agent":"batter-ecology-source-audit/1.0","Accept-Encoding":"identity"}) as q:
            d["http"]=q.status_code;d["content_type"]=q.headers.get("Content-Type")
            if q.status_code!=200:raise ValueError("HTTP "+str(q.status_code))
            size=q.headers.get("Content-Length")
            if size is not None and int(size)>CAP:raise ValueError("compressed size cap")
            total=0
            with open(p,"wb") as f:
                for chunk in q.iter_content(65536):
                    total+=len(chunk)
                    if total>CAP:raise ValueError("compressed size cap")
                    f.write(chunk)
            if size is not None and q.headers.get("Content-Encoding","identity")=="identity" and total!=int(size):raise ValueError("size mismatch")
        d["bytes"]=p.stat().st_size;d["sha256"]=hashlib.sha256(p.read_bytes()).hexdigest()
        with zipfile.ZipFile(p) as z:
            members=z.infolist()
            if sum(m.file_size for m in members)>UNPACK:raise ValueError("expanded size cap")
            if z.testzip() is not None:raise ValueError("CRC")
            for m in members:
                name=pathlib.PurePosixPath(m.filename.replace("\\","/"))
                if name.is_absolute() or ".." in name.parts or (m.external_attr>>16)&0o170000==0o120000:raise ValueError("unsafe member")
            d.update(status="ZIP_VERIFIED",members=len(members),expanded_bytes=sum(m.file_size for m in members),crc=True)
        return p
    except Exception as e:
        d.update(status="SOURCE_STOP",error_type=type(e).__name__,reason=str(e)[:200])
        p.unlink(missing_ok=True)
        return None
REQ={
"ds2825":{"SiteID","SName","Night","Period","Manual","Files","N_Files","Deployment","Ecoregion","Lifeform"},
"ds2827":{"SiteID","Date","Percent_Conifer_Tree_Cover","Percent_Hardwood_Tree_Cover","Percent_Regen_Tree_Cover","Percent_Shrub_Cover","Percent_Herbaceous_Cover","Ecoregion","Lifeform"},
"ds2828":{"SiteID","Date","Total_Tree_Percent_Cover","Shrub_Percent_Cover","Herb_Percent_Cover","Ecoregion","Lifeform"}}
def inspect(id,p,root):
    d=R["sources"][id]
    try:
        dest=root/id;dest.mkdir()
        with zipfile.ZipFile(p) as z:
            for m in z.infolist():
                parts=pathlib.PurePosixPath(m.filename.replace("\\","/")).parts
                if any(s.lower().endswith(".gdb") for s in parts) and not m.is_dir():
                    out=dest.joinpath(*parts);out.parent.mkdir(exist_ok=True,parents=True)
                    with z.open(m) as a,open(out,"wb") as b:shutil.copyfileobj(a,b)
        candidates=[];inv=[]
        for db in sorted(dest.rglob("*.gdb")):
            for layer,geom in pyogrio.list_layers(db):
                info=pyogrio.read_info(db,layer=layer);fields=list(info["fields"])
                inv.append({"name":str(layer),"geometry":str(geom),"fields":fields,"features":int(info["features"]),"crs":str(info["crs"])})
                if REQ[id].issubset(fields):candidates.append((db,layer))
        d["layer_inventory"]=inv
        if len(candidates)!=1:raise ValueError("expected exactly one source layer with documented fields")
        db,layer=candidates[0];g=pyogrio.read_dataframe(db,layer=layer,columns=sorted(REQ[id]))
        d["rows"]=len(g);d["missing"]={c:int(g[c].isna().sum()) for c in sorted(REQ[id])}
        d["n_sites"]=int(g.SiteID.nunique())
        d["status"]="SCHEMA_READ"
        return g
    except Exception as e:
        d.update(status="SCHEMA_STOP",error_type=type(e).__name__,reason=str(e)[:200])
        return None
def text(s):
    return s.fillna("").astype(str).str.strip()
def yr(s):
    # A single explicit four-digit year; reject ambiguous short years.
    return text(s).map(lambda x:int(m[0]) if len(m:=re.findall(r"(?<!\d)(?:19|20)\d{2}(?!\d)",x))==1 else np.nan)
def countmap(s):
    return {str(k):int(v) for k,v in s.value_counts(dropna=False).items()}
def cover(s):
    z=text(s).str.replace(r"%$","",regex=True).str.strip()
    a=pd.to_numeric(z,errors="coerce")
    return a.where(a.between(0,100))
with tempfile.TemporaryDirectory() as td:
    root=pathlib.Path(td);tables={}
    for id in REQ:
        p=download(id)
        if p is not None:
            g=inspect(id,p,root)
            if g is not None:tables[id]=g
        save()
    if "ds2825" in tables:
        b=tables["ds2825"].copy()
        b["site"]=text(b.SiteID);b["year"]=yr(b.Night)
        b["name"]=text(b.SName).str.lower().str.replace(r"\s+","_",regex=True)
        b["manual"]=text(b.Manual).str.upper()
        b["files"]=pd.to_numeric(b.Files,errors="coerce")
        good=b.site.ne("")&b.year.isin([2016,2017])&b.name.str.fullmatch(r"[a-z]+_[a-z]+")&b.manual.eq("C")&b.files.gt(0)
        c=b[good].copy()
        R["bat"]={"year_counts":countmap(b.year),"manual_counts":countmap(b.manual),"literal_labels":int(b.name.nunique()),"confirmed_rows":len(c),"confirmed_sites":int(c.site.nunique()),"confirmed_site_years":int(c.groupby(["site","year"]).ngroups),"confirmed_species":countmap(c.name),"confirmed_site_nights":int(c.groupby(["site","year","Night"]).ngroups),"deployment_year_agreement":int((yr(c.Deployment)==c.year).sum()),"known_total_effort":False,"all_zero_nights_observable":False}
        summaries=[]
        for id,year,cols in [
          ("ds2827",2016,["Percent_Conifer_Tree_Cover","Percent_Hardwood_Tree_Cover","Percent_Regen_Tree_Cover","Percent_Shrub_Cover","Percent_Herbaceous_Cover"]),
          ("ds2828",2017,["Total_Tree_Percent_Cover","Shrub_Percent_Cover","Herb_Percent_Cover"])]:
            if id not in tables:continue
            v=tables[id].copy();v["site"]=text(v.SiteID);v["year"]=yr(v.Date);v["date"]=text(v.Date)
            valid=v[v.site.ne("")&v.year.eq(year)].copy()
            rawcols={col:countmap(text(valid[col])) for col in cols}
            # Record only cover value distributions (not site or specimen IDs).
            R["sources"][id]["cover_value_counts"]=rawcols
            goodrows=[];amb=0;incomplete=0
            for site,g in valid.groupby("site"):
                # Exactly one assessment date and consistent site-level fields.
                if g.date.nunique()!=1 or any(text(g[col]).replace("",np.nan).dropna().nunique()>1 for col in cols+["Ecoregion","Lifeform"]):
                    amb+=1;continue
                vals=[cover(g[col]).dropna().unique() for col in cols]
                if any(len(a)!=1 for a in vals):incomplete+=1;continue
                goodrows.append({"site":site,"year":year,"eco":text(g.Ecoregion).iloc[0],"lifeform":text(g.Lifeform).iloc[0],**{col:float(a[0]) for col,a in zip(cols,vals)}})
            vout=pd.DataFrame(goodrows)
            result={"year":year,"source_sites":int(valid.site.nunique()),"unambiguous_complete_numeric_sites":len(vout),"ambiguous":amb,"incomplete":incomplete}
            if len(vout):
                pairs=c[c.year.eq(year)].merge(vout,on=["site","year"],how="inner",validate="many_to_one")
                result.update(matched_sites=int(pairs.site.nunique()),matched_species=countmap(pairs.name),matched_confirmed_rows=len(pairs),matched_detected_site_nights=int(pairs.groupby(["site","Night"]).ngroups),ecoregion_site_counts=countmap(pairs[["site","eco"]].drop_duplicates().eco),lifeform_site_counts=countmap(pairs[["site","lifeform"]].drop_duplicates().lifeform))
                # Public released polygon footprint: only identify block when entire site
                # footprint lies inside one 50 km block, no local point reconstruction.
                try:
                    proj=c[c.year.eq(year)&c.site.isin(pairs.site)].to_crs(6933)
                    bounds=proj.geometry.bounds.assign(site=proj.site.to_numpy()).groupby("site").agg({"minx":"min","miny":"min","maxx":"max","maxy":"max"})
                    finite=np.isfinite(bounds).all(axis=1)
                    bins=np.floor(bounds/50000)
                    inside=finite&(bins.minx==bins.maxx)&(bins.miny==bins.maxy)
                    result.update(public_footprint_in_one_block_sites=int(inside.sum()),public_50km_blocks=int(bins.loc[inside,["minx","miny"]].drop_duplicates().shape[0]))
                except Exception as e:
                    result["public_geometry_stop"]=type(e).__name__
            summaries.append(result)
        R["joins"]=summaries
    R["status"]="SOURCE_CENSUS_COMPLETE_NO_FIT" if tables else "SOURCE_ACCESS_STOP"
    save()
