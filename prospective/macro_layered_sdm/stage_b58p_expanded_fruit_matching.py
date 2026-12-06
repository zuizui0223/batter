"""B58P: exact B58N protocol on predeclared expanded fruit trait sources.
No original score is altered. Source insertion occurs before support or scores.
"""
import hashlib,sys
from pathlib import Path
p=Path(__file__).with_name("stage_b58n_fruit_functional_matching.py")
raw=p.read_bytes()
assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="7c84faf6c367cd6f423a2a2b864f6e2f4627d2ab"
s=raw.decode()
marker='traits.index.name="accepted_id";traits.to_csv(OUT/"plant_log_traits.csv")'
assert s.count(marker)==1
insert=r'''
# Source expansion frozen by B58P protocol; preserve exact prior traits before filling.
import pyreadr
SOURCE_ARM=sys.argv[4]
req(SOURCE_ARM in ["expanded","guerra_only"],"fixed source arm")
O=recover("b58o.zip","b8f574471cbaad6b65ed59dc417ffa271315f589e5a04521036e647164beae72",["Guerra2025_DatasetS2.xlsx","frubase.tsv","frubase_metadata.csv","traits_plants.rda","source_receipt.json"])
req(sha(O["Guerra2025_DatasetS2.xlsx"])=="2505d9df81bd803518c2edb248c6c530a178b9e90dfd506f389c1ac0aa3e5b9e","Guerra pin")
req(sha(O["frubase.tsv"])=="8234589b469386d10c94bea155d067cb6b29eae3acb5f930082cbb5e175f0032","FRUBASE pin")
req(sha(O["frubase_metadata.csv"])=="18d05c43b1f324c3e9bd05dee624b29d87f291294ef7384308797a701916a134","FRUBASE metadata")
req(sha(O["traits_plants.rda"])=="f7ecca4ff6be392dc785b8ed10d0e66ce35e04525b40d3f432384d423b03d119","Manu pin")
rr=json.loads(O["source_receipt.json"]);req(rr["union_fruit_diameter_plants"]==165,"B58O union pin")
for tag in ["Guerra","FRUBASE","Manu"]:req(rr["sources"][tag]["status"]=="PASS","source gate "+tag)
oldtraits=traits.copy();dims=["FRDIAM","FRLENG","SDIAM","SLENG"]
fruitids=set(L.loc[L.status=="matched","accepted_id"])
req(int(oldtraits.loc[oldtraits.index.isin(fruitids),"FRDIAM"].notna().sum())==66,"original diameter")
gd=pd.read_excel(io.BytesIO(O["Guerra2025_DatasetS2.xlsx"]),sheet_name="Fruit_and_seed_traits")
gmap={"FRDIAM":"Mean_Fruit_width","FRLENG":"Mean_Fruit_length","SDIAM":"Mean_Seed_width","SLENG":"Mean_Seed_length"}
req(len(gd)==2406 and set(gmap.values())|{"WCVP_plant_species_name"}<=set(gd.columns),"Guerra actual schema")
fd=pd.read_csv(io.BytesIO(O["frubase.tsv"]),sep="\t",comment="#",encoding="latin-1",dtype=str,keep_default_na=False)
fd.columns=fd.columns.str.lower().str.strip();fd=fd[fd.area.str.casefold()=="ntamerica"].copy()
req(len(fd)==277,"Neotropical FRUBASE rows");fd["name"]=fd.gen.str.strip()+" "+fd.sp.str.strip()
(OUT/"traits_plants.rda").write_bytes(O["traits_plants.rda"])
md=pyreadr.read_r(str(OUT/"traits_plants.rda"))["traits_plants"];req(len(md)==392,"Manu rows")
md["name"]=md.index.astype(str)
provenance=[];overlap=[];aggrows=[]
tables={}
for tag,frame,name,colmap in [("Guerra",gd,"WCVP_plant_species_name",gmap),("Manu",md,"name",{"FRDIAM":"Fruit.width..mm.","FRLENG":"Fruit.length..mm."}),("FRUBASE",fd,"name",{"FRDIAM":"diam","FRLENG":"leng"})]:
    f=frame.copy();f["accepted_id"]=f[name].map(norm).map(lookup)
    agg={}
    for k,col in colmap.items():
        req(col in f,"source column "+col)
        val=pd.to_numeric(f[col],errors="coerce")
        q=pd.DataFrame({"accepted_id":f.accepted_id,"value":val})
        q=q[q.accepted_id.notna()&np.isfinite(q.value)&(q.value>0)].copy()
        q["log"]=np.log(q.value)
        vals={}
        for plant,a in q.groupby("accepted_id"):
            x=np.unique(a.log.to_numpy());v=float(np.median(x));vals[plant]=v
            aggrows.append({"source":tag,"accepted_id":plant,"trait":k,"value":float(np.exp(v)),
                            "rows":len(a),"distinct":len(x),"min_value":float(np.exp(x.min())),"max_value":float(np.exp(x.max()))})
        agg[k]=pd.Series(vals,dtype=float)
        if k in oldtraits:
            common=oldtraits[k].dropna().index.intersection(agg[k].index)
            for plant in common:
                overlap.append({"source":tag,"accepted_id":plant,"trait":k,"original_log":oldtraits.loc[plant,k],"new_log":agg[k][plant]})
    tables[tag]=agg
req(len(set(tables["Guerra"]["FRDIAM"].index)&fruitids)==143,"Guerra fruit diameter census")
req(len(set(tables["Manu"]["FRDIAM"].index)&fruitids)==13,"Manu fruit diameter census")
req(len(set(tables["FRUBASE"]["FRDIAM"].index)&fruitids)==5,"FRUBASE fruit diameter census")
src_count={}
for k in dims:
    if SOURCE_ARM=="guerra_only":
        traits[k]=np.nan
        traits[k+"_sources"]=np.nan
        choice=pd.Series("",index=traits.index,dtype=object)
        priority=["Guerra"]
    else:
        choice=pd.Series(np.where(traits[k].notna(),"Pizo",""),index=traits.index,dtype=object)
        priority=["Guerra","Manu","FRUBASE"]
    for tag in priority:
        if k not in tables[tag]:continue
        a=tables[tag][k].reindex(traits.index)
        mask=traits[k].isna()&a.notna()
        traits.loc[mask,k]=a[mask]
        traits.loc[mask,k+"_sources"]=np.nan # row-count is not a reference-count.
        choice.loc[mask]=tag
    if SOURCE_ARM=="expanded":
        ok=oldtraits[k].notna()
        close(traits.loc[ok,k],oldtraits.loc[ok,k],"original values unchanged")
    for plant,v in choice.items():
        if v:provenance.append({"accepted_id":plant,"trait":k,"source":v,"log_value":float(traits.loc[plant,k])})
    src_count[k]=choice[choice!=""].value_counts().to_dict()
close(traits.HEIGHT.fillna(-999),oldtraits.HEIGHT.fillna(-999),"GIFT height unchanged")
expected_n=165 if SOURCE_ARM=="expanded" else 143
req(int(traits.loc[traits.index.isin(fruitids),"FRDIAM"].notna().sum())==expected_n,"expanded diameter census")
pd.DataFrame(provenance).to_csv(OUT/"expanded_trait_provenance.csv",index=False)
pd.DataFrame(overlap).to_csv(OUT/"source_overlap_log_traits.csv",index=False)
pd.DataFrame(aggrows).to_csv(OUT/"additional_trait_aggregates.csv",index=False)
source_extension={"arm":SOURCE_ARM,"trait_source_counts":src_count,
                  "original_diameter_plants":66,"new_diameter_plants":expected_n,
                  "source_overlap_rows":len(overlap),"source_priority":"Pizo > Guerra > Manu > FRUBASE" if SOURCE_ARM=="expanded" else "Guerra only"}
save(OUT/"source_extension.json",source_extension)
print("B58P_EXPANSION",json.dumps(source_extension),flush=True)
'''
s=s.replace(marker,insert+"\n"+marker)
marker2='save(OUT/"source_summary.json",source)'
assert s.count(marker2)==1
s=s.replace(marker2,'source["expansion"]=source_extension\n'+marker2)
s=s.replace("B58N","B58P")
exec(compile(s,str(p),"exec"),globals())
