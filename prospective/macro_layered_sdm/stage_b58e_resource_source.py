"""B58E resource source census only: no effects or bat response scoring."""
from pathlib import Path
import json,hashlib,io,re,sys
from urllib.parse import urljoin,quote
import requests
import pandas as pd
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
r={"stage":"B58E resource source gate","effect_scoring":False}
def save(): (OUT/"source_receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False,default=str))
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(s):return " ".join(str(s).strip().casefold().replace("_"," ").split())
def get(url,limit):
    with requests.get(url,stream=True,timeout=(20,120),headers={"User-Agent":"batter-research-source-audit/1.0"}) as q:
        q.raise_for_status()
        b=bytearray()
        for c in q.iter_content(1024*1024):
            if c:b.extend(c)
            if len(b)>limit:raise ValueError("byte budget")
        return bytes(b)
def gitblob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def binomial(x):return bool(re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",x)) and not x.endswith((" sp"," spp"," cf"," aff"," indet"))
def neobat():
    pins={"Records":"71f179a152a262d7a98d7bb4e633cf136bc39f98","Sites":"f9672a8b5542b8f4ecd3434ca798756f865df541","References":"9061aa7a2b2f44a1aa23273a87cba6183af823b1"}
    base="https://raw.githubusercontent.com/gflorezm/NeoBat_Interactions/d25292d19be32a85a21c60384a3f2d818e8081de/Data/"
    tab={};receipt={}
    for n,pin in pins.items():
        f=f"NeoBat_Interactions_{n}.csv";b=get(base+f,2*1024**2);assert gitblob(b)==pin
        (OUT/f).write_bytes(b);encoding="utf-8"
        try:b.decode(encoding)
        except UnicodeDecodeError:
            encoding="latin-1"
            # Reversible byte mapping, not a claim about the original encoding.
            # Only ASCII binomial fields/labels/keys enter quantitative use.
            assert b.decode(encoding).encode(encoding)==b
        a=pd.read_csv(io.BytesIO(b),encoding=encoding,dtype=str,keep_default_na=False)
        tab[n]=a;receipt[n]={"rows":len(a),"columns":list(a),"sha256":sha(b),"gitblob":pin,"encoding":encoding}
    a,s,t=(tab[k] for k in ["Records","Sites","References"])
    assert len(a)==2571 and a.IDCode.is_unique and s.SiteCode.is_unique and t.RefCode.is_unique
    assert a.SiteCode.isin(s.SiteCode).all() and a.RefCode.isin(t.RefCode).all()
    for name,df in [("Records",a),("Sites",s),("References",t)]:
        for k in ["IDCode","SiteCode","RefCode","Interaction"]:
            if k in df:
                assert df[k].map(str.isascii).all(),(name,k)
    assert set(a.Interaction)=={"Frugivory","Nectarivory"}
    a["bat"]=a.CurrentBatSpecies.map(norm);a["plant"]=a.CurrentPlantSpecies.map(norm)
    good=a.bat.map(binomial)&a.plant.map(binomial)
    link=a[good][["bat","plant","Interaction","RefCode","SiteCode","PlantFamily"]].copy()
    kinds=link.Interaction.value_counts().to_dict()
    link.to_csv(OUT/"neobat_binomial_interactions.csv",index=False)
    r["NeoBat"]={"status":"PASS","tables":receipt,"interaction_labels":a.Interaction.value_counts().to_dict(),
      "exact_binomial_rows":len(link),"unique_bats":int(link.bat.nunique()),"unique_plants":int(link.plant.nunique()),
      "unique_pairs":len(link[["bat","plant"]].drop_duplicates()),"qualified_interactions":kinds,
      "unique_food_lists_by_interaction":{k:{"bats":int(g.bat.nunique()),"plants":int(g.plant.nunique()),"pairs":len(g[["bat","plant"]].drop_duplicates())} for k,g in link.groupby("Interaction")}}
    save();print("B58E_NEOBAT",json.dumps(r["NeoBat"]),flush=True)
def dryad():
    base="https://datadryad.org"
    u=base+"/api/v2/datasets/"+quote("doi:10.5061/dryad.hmgqnk9gf",safe="")
    data=json.loads(get(u,3*1024**2))
    links=data["_links"]
    ver=json.loads(get(urljoin(base,links["stash:versions"]["href"]),3*1024**2))
    versions=ver["_embedded"]["stash:versions"]
    chosen=[x for x in versions if str(x.get("publicationDate","")).startswith("2021-06-09")]
    if len(chosen)!=1:
        if len(versions)!=1:raise ValueError("ambiguous version; inspect catalogue")
        chosen=versions
    v=chosen[0]
    files=json.loads(get(urljoin(base,v["_links"]["stash:files"]["href"]),3*1024**2))
    fl=files["_embedded"]["stash:files"]
    r["Dryad"]={"status":"CATALOG","version":v,"files":[{"path":f.get("path"),"size":f.get("size"),"digest":f.get("digest"),"digestType":f.get("digestType"),"links":f.get("_links")} for f in fl]}
    save()
    print("B58E_DRYAD_CATALOG",json.dumps({"version":v.get("versionNumber"),"files":[{"path":f.get("path"),"size":f.get("size")} for f in fl]}),flush=True)
    for name in ["README.txt","plant_species_data.csv","occurrences.csv"]:
        hit=[f for f in fl if Path(f["path"]).name==name];assert len(hit)==1
        f=hit[0];assert int(f["size"])<120*1024**2
        b=get(urljoin(base,f["_links"]["stash:download"]["href"]),120*1024**2)
        assert len(b)==int(f["size"]),"source size mismatch"
        if f.get("digest") and f.get("digestType"):
            algo=f["digestType"].lower().replace("-","")
            assert hashlib.new(algo,b).hexdigest().lower()==f["digest"].lower(),"source digest mismatch"
        (OUT/name).write_bytes(b)
        z={"bytes":len(b),"sha256":sha(b)}
        if name.endswith(".csv"):
            a=pd.read_csv(io.BytesIO(b),nrows=6)
            z["columns"]=list(a);z["sample"]=a.fillna("").astype(str).to_dict("records")
            z["rows"]=sum(len(x) for x in pd.read_csv(io.BytesIO(b),chunksize=100000))
        else:z["readme"]=b.decode("utf-8",errors="replace")
        r["Dryad"].setdefault("recovered",{})[name]=z;save()
    r["Dryad"]["status"]="PASS";save()
    print("B58E_DRYAD",json.dumps(r["Dryad"]["recovered"],ensure_ascii=False),flush=True)
for k,fn in [("NeoBat",neobat),("Dryad",dryad)]:
    try:fn()
    except Exception as e:
        r.setdefault(k,{})["status"]="SOURCE_STOP"
        r[k]["error"]=type(e).__name__+": "+str(e)[:250]
        save();print("B58E_SOURCE_STOP",k,r[k]["error"],flush=True)
save()
