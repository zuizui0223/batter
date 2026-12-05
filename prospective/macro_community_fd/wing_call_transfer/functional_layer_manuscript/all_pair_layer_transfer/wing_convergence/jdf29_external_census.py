"""Audit recovered Erasmy original tables without fitting or imputing strata."""
import csv,io,json,collections,hashlib,zipfile,sys
from pathlib import Path
b=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(b).hexdigest()=="671ab124e61a3149d0fd7aec0099c9c3aec451f4459b2c3b90af442764b04473"
z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
sha=lambda x:hashlib.sha256(x).hexdigest()
def read(name,digest):
    m=[x for x in z.namelist() if Path(x).name==name]
    assert len(m)==1,m
    raw=z.read(m[0]);assert sha(raw)==digest
    return raw.decode("utf-8-sig")
def tab(txt):
    return list(csv.DictReader(io.StringIO(txt),dialect=csv.Sniffer().sniff(txt[:10000],delimiters=",;\t")))
s=tab(read("erasmy_species_act.csv","4c15238f71d03c29ea431cd1c213e5d1482c24af6c9452d46c37d6b9223668d7"))
g=tab(read("erasmy_guildact.csv","db11b3f442c5b192bcf02440b53df649f747de6e9296d3f3bec902cd9ccf40a3"))
readme=read("erasmy_README_verticalstrat_models.txt","7fd0476274201fe74490f0454888dd8a5f9c90a841a577e3e6f4c0a8b366f5b3")
keys=["plot","plot_def","date","habitat","structure","height"]
K=lambda r:tuple(r[k] for k in keys)
G=collections.defaultdict(list)
for r in g:G[K(r)].append(r)
S=collections.Counter(K(r) for r in s)
sp=[k for k in s[0] if k not in keys+["temp.mean"]]
ctx=collections.defaultdict(list)
for r in s:ctx[tuple(r[k] for k in keys[:-1])].append(r)
def freq(t,k):return dict(collections.Counter(r[k] for r in t))
def stats(rr):
    return {"rows":len(rr),"unique_plot":len({r["plot"] for r in rr}),"plot_defs":sorted({r["plot_def"] for r in rr}),"dates":len({r["date"] for r in rr}),"height_counts":freq(rr,"height"),"structure_counts":freq(rr,"structure")}
summary={"original_sha256_verified":True,"readme":readme,"species_rows":len(s),"guild_rows":len(g),"columns_species":list(s[0]),"columns_guild":list(g[0]),"species_labels":sp,"values":{k:freq(s,k) for k in ["plot","plot_def","habitat","structure","height"]},"dates":sorted({r["date"] for r in s}),"guild":freq(g,"guild"),"effort":freq(g,"recnights.plot"),"unique_species_keys":len(S),"duplicate_species_keys":sum(v-1 for v in S.values()),"unique_guild_keys":len(G),"key_difference_species_guild":len(set(S)^set(G)),"guild_multiplicity":dict(collections.Counter(map(len,G.values()))),"effort_disagreements":sum(len({r["recnights.plot"] for r in v})>1 for v in G.values()),"contexts_by_height_set":dict(collections.Counter("|".join(sorted({r["height"] for r in v})) for v in ctx.values())),"context_count":len(ctx),"plot_audit":{p:stats([r for r in s if r["plot"]==p]) for p in sorted({r["plot"] for r in s})},"plot_def_audit":{p:stats([r for r in s if r["plot_def"]==p]) for p in sorted({r["plot_def"] for r in s})},"positive_counts_by_label":{k:sum(float(r[k])>0 for r in s) for k in sp},"total_by_label":{k:sum(float(r[k]) for r in s) for k in sp}}
print("JDF29_ERASMY_CENSUS",json.dumps(summary,ensure_ascii=False))
Path("jdf29_erasmy_census").mkdir(exist_ok=True)
Path("jdf29_erasmy_census/receipt.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False))
