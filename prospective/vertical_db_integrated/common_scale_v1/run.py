"""One scale for every claim that the database can test: a rank correlation inside each forest, pooled over forests.
python3 run.py  (needs ../voice_bone_v1; 3-layer part needs the v9 sqlite as argv[1])"""
import pathlib,sys,sqlite3,json,numpy as np,pandas as pd
from scipy.stats import rankdata,t as tdist
H=pathlib.Path(__file__).resolve().parent; sys.path.insert(0,str(H.parent/'voice_bone_v1')); import common as cm
rng=np.random.default_rng(20261225); N=4999; SP=cm.SP.copy(); SP['pfn']=-SP.lp; SP['plant']=-SP.inv; SP['open']=np.where(SP.guild=='aerial',1.,np.where(SP.guild.isin(['animal_glean','trawl','flutter']),0.,np.nan)); SP['fruit']=np.where(SP.guild=='fruit',1.,np.where(SP.guild.notna()&(SP.guild!='unknown'),0.,np.nan))
Rk=lambda a:rankdata(a,axis=-1); C=lambda a:(lambda c:c/np.maximum(np.sqrt((c*c).sum(-1,keepdims=True)),1e-12))(a-a.mean(-1,keepdims=True))
def pool(z,w,ax=-1): return (z*w).sum(ax)/w.sum()
def hk(z,w):
    k=len(z)
    if k<3: return np.nan,np.nan,np.nan
    v=1.06/w; W=1/v; m=(W*z).sum()/W.sum(); Q=(W*(z-m)**2).sum(); t2=max(0,(Q-(k-1))/(W.sum()-(W**2).sum()/W.sum())); W=1/(v+t2); m=(W*z).sum()/W.sum(); se=np.sqrt(max((W*(z-m)**2).sum()/(k-1),1e-9)/W.sum()); c=tdist.ppf(.975,k-1); return np.tanh(m-c*se),np.tanh(m+c*se),100*max(0,(Q-(k-1))/Q) if Q>0 else 0
def effect(d,x,name,block,pairs=False,minn=4,phylo=False,ycol='q',two=True,part=None):
    """pairs: |trait difference| against |difference in y|. phylo: tree distance in place of the trait"""
    if not phylo: d=d.assign(_x=d.taxon_key.map(SP[x])).dropna(subset=['_x'])
    P=[(l,h.taxon_key.values,h[ycol].values) for (l,_),h in d.groupby(['landscape_id','panel_id']) if len(h)>=minn and np.ptp(h[ycol].values)>0 and (phylo or h._x.nunique()>1)]
    if not P: return None
    S=np.unique(np.concatenate([k for _,k,_ in P])); ix=pd.Index(S); K=cm.cov_of(S); L=np.linalg.cholesky(K+1e-8*np.eye(len(S))); v=None if phylo else SP[x].reindex(S).values.astype(float); F=sorted({l for l,_,_ in P})
    sh=np.array([rng.permutation(len(S)) for _ in range(N)]); obs=np.arange(len(S))[None]
    bm=None if phylo else rng.standard_normal((N,len(S)))@L.T
    if bm is not None and set(np.unique(v))<={0.,1.}: bm=(Rk(bm)>len(S)-v.sum()).astype(float)
    def z_of(kind):
        out={f:[] for f in F}
        for l,k,y in P:
            i=ix.get_indexer(k); n=len(k); a,b=np.triu_indices(n,1)
            if phylo:
                o=obs if kind=='o' else sh; X=-K[o[:,i[a]],o[:,i[b]]]; Y=np.abs(y[a]-y[b])
            else:
                V=v[None] if kind=='o' else v[sh] if kind=='s' else bm; V=V[:,i]; X=np.abs(V[:,a]-V[:,b]) if pairs else V; Y=np.abs(y[a]-y[b]) if pairs else y
            r=C(Rk(X))@C(Rk(Y)[None])[0]; out[l].append((np.arctanh(np.clip(r,-.97,.97)),max(n-3,1)))
        return np.array([sum(z*w for z,w in out[f])/sum(w for _,w in out[f]) for f in F]),np.array([np.mean([w for _,w in out[f]]) for f in F],float)
    z,w=z_of('o'); z=z[:,0]; m=pool(z,w); lo,hi,i2=hk(z,w); r=dict(block=block,name=name,rho=np.tanh(m),lo=lo,hi=hi,forests=len(F),positive=int((z*np.sign(m)>0).sum()),species=len(S),I2=i2)
    tail=lambda q:(1+(np.abs(q)>=abs(m)-1e-12).sum())/(N+1)
    zs,_=z_of('s'); r['p_shuffle']=tail(pool(zs.T,w))
    if not phylo: zb,_=z_of('b'); r['p_tree']=tail(pool(zb.T,w))
    r['p']=max(r['p_shuffle'],r.get('p_tree',0)); lf=[np.tanh(pool(np.delete(z,j),np.delete(w,j))) for j in range(len(F))] if len(F)>1 else [np.nan]; r['drop_forest_min']=min(lf,key=lambda q:q*np.sign(m)); r['forest_rho']={f:round(float(np.tanh(a)),2) for f,a in zip(F,z)}; return r
R=[]; add=lambda *a,**k:R.append(effect(*a,**k)); ie,ph=cm.ie,cm.ph; ca=cm.ca[~cm.ca.landscape_id.isin(['Tolima'])]; ci=ca[(ca.inv>=90)&~ca.hdc.astype(bool)]
T={'lb':'声: 帯域が狭い','pfn':'声: 音が低い','dur':'声: 音が長い','lr':'骨: 第3/第5指比','ar':'翼: 縦横比','wl':'翼: 翼面荷重','mass':'体重','fa':'前腕長','open':'開けた空間で採餌','plant':'植物食の割合','fruit':'果実食'}
for x in('lb','pfn','dur','lr','ar','wl','mass','fa','open'): add(ie,x,T[x],'虫食い・録音')
for x in('lr','lb','pfn','dur','ar','wl','mass','fa','plant','fruit'): add(ph,x,T[x],'ヘラコウモリ科・捕獲')
for x in('lb','lr','wl','mass'): add(ci,x,T[x],'虫食い・捕獲')
for x in('lr','mass','plant'): add(ca,x,T[x],'全種・捕獲')
add(ie,'lb','声が違うほど高さの差が大きい','種対',pairs=True); add(ph,'lr','骨が違うほど高さの差が大きい','種対',pairs=True); add(ph,'lb','声が違うほど高さの差が大きい(捕獲)','種対',pairs=True); add(ca,'','系統が遠いほど高さの差が大きい(捕獲)','種対',phylo=True); add(ie,'','系統が遠いほど高さの差が大きい(録音)','種対',phylo=True)
# order repeats between forests
def repeat(d,name,mn=5):
    g=d.groupby(['landscape_id','taxon_key']).q.mean().unstack(0); F=list(g.columns); V=g.values; pr=[]
    for i in range(len(F)):
        for j in range(i):
            k=np.isfinite(V[:,i])&np.isfinite(V[:,j])
            if k.sum()>=mn and np.ptp(V[k,i])>0 and np.ptp(V[k,j])>0: pr.append((i,j,np.where(k)[0]))
    def st(sel=None,perm=False):
        z=[];w=[]
        for i,j,k in pr:
            b=V[k,j]; b=rng.permutation(b) if perm else b; r=np.corrcoef(rankdata(V[k,i]),rankdata(b))[0,1]; c=1 if sel is None else sel[i]*sel[j]; z.append(np.arctanh(np.clip(r,-.97,.97))); w.append((len(k)-3)*c)
        w=np.array(w,float); return np.nan if w.sum()==0 else (np.array(z)*w).sum()/w.sum()
    m=st(); nu=np.array([st(perm=True) for _ in range(1999)]); use=sorted({i for p in pr for i in p[:2]}); bs=[st(np.bincount(rng.choice(use,len(use)),minlength=len(F))) for _ in range(999)]; bs=np.array(bs)[np.isfinite(bs)]; pos=np.mean([np.corrcoef(rankdata(V[k,i]),rankdata(V[k,j]))[0,1]>0 for i,j,k in pr])
    lf=[st(np.where(np.arange(len(F))==u,0,1)) for u in use]
    return dict(block='森林間',name=name,rho=np.tanh(m),lo=np.tanh(np.quantile(bs,.025)),hi=np.tanh(np.quantile(bs,.975)),forests=len(use),positive=round(pos*100),species=int((np.isfinite(V).sum(1)>1).sum()),I2=np.nan,p_shuffle=(1+(np.abs(nu)>=abs(m)).sum())/2000,p=(1+(np.abs(nu)>=abs(m)).sum())/2000,drop_forest_min=np.tanh(np.nanmin(lf)),pairs=len(pr),forest_rho={})
R.append(repeat(ca,'上下の並びが別の森でも同じ(捕獲)')); R.append(repeat(ie,'上下の並びが別の森でも同じ(録音)'))
# layers used, three layers, recordings
if len(sys.argv)>1:
    db=sqlite3.connect(f'file:{sys.argv[1]}?mode=ro',uri=True); q=pd.read_sql("select landscape_id,panel_id,layer_native,concept_key taxon_key,sum(count) n,sum(effort) e from int_layer_obs where concept_key is not null and (source_id in('A2:profiles_Amana','A2:profiles_Bavarian','A2:erasmy_E1') or source_id like 'A+:erasmy%') group by 1,2,3,4",db); q['taxon_key']=q.taxon_key.replace({'cnephaeus_nilssonii':'eptesicus_nilssonii','cnephaeus_serotinus':'eptesicus_serotinus'}); q['e']=q.e.where(q.e>0).fillna(1.); q['r']=q.n/q.e; g=q.groupby(['landscape_id','panel_id','taxon_key']); b=g.agg(n=('n','sum'),k=('r','size'),s=('r','sum'),ss=('r',lambda a:(a*a).sum())).reset_index(); b=b[(b.n>=5)&(b.k==3)]; b['q']=b.s**2/b.ss; b=b[b.taxon_key.map(SP.inv).ge(90)]
    for x in('lb','dur'): add(b,x,{'lb':'帯域が狭い種ほど使う層が多い','dur':'音が長い種ほど使う層が多い'}[x],'使う層の数')
R=pd.DataFrame([r for r in R if r]); p=R.p.values; o=np.argsort(p); h=np.empty(len(p)); m=0
for i,j in enumerate(o): m=max(m,min(1,p[j]*(len(p)-i))); h[j]=m
R['p_holm']=h; bh=np.empty(len(p)); m=1
for i in range(len(p)-1,-1,-1): m=min(m,p[o[i]]*len(p)/(i+1)); bh[o[i]]=m
R['q_fdr']=bh; R.drop(columns='forest_rho').to_csv(H/'results/common_scale.csv',index=False); json.dump({f'{a}|{b}':c for a,b,c in zip(R.block,R.name,R.forest_rho)},open(H/'results/forest_rho.json','w'),ensure_ascii=False,indent=1)
pd.set_option('display.width',250); print(R[['block','name','rho','lo','hi','forests','positive','species','I2','p_shuffle','p_tree','p','p_holm','q_fdr','drop_forest_min']].round(3).to_string())
