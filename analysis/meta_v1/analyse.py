"""python3 analyse.py : reads inputs/surveys.csv and ../voice_bone_v1 (tree). One effect per forest, then a random-effects synthesis."""
import sys,json,numpy as np,pandas as pd
sys.path.insert(0,'../voice_bone_v1'); import common as cm
from scipy.stats import rankdata,t as T,chi2,norm
rng=np.random.default_rng(20261225); N=9999; D=pd.read_csv('inputs/surveys.csv'); fm=D.drop_duplicates('taxon_key').set_index('taxon_key').family.dropna()
for k,f in fm.items():
    if k not in cm.fams.index: cm.fams[k]=f
D['plant']=100-D.invertebrate_diet; D['fruit']=np.where(D.guild=='fruit',1.,np.where(D.guild.notna()&(D.guild!='unknown'),0.,np.nan)); D['open']=np.where(D.guild=='aerial',1.,np.where(D.guild.isin(['animal_glean','trawl','flutter']),0.,np.nan))
Rk=lambda a:rankdata(a,axis=-1); C=lambda a:(lambda c:c/np.maximum(np.sqrt((c*c).sum(-1,keepdims=True)),1e-12))(a-a.mean(-1,keepdims=True))
CAP=D[(D.method=='capture')]; PH=CAP[CAP.family=='Phyllostomidae']; REC=D[(D.method=='acoustic')&(D.invertebrate_diet.fillna(100)>=90)&~D.high_duty&(D.landscape_id!='Greensboro')]
def model(z,v):
    k=len(z); w=1/v; m=(w*z).sum()/w.sum(); Q=(w*(z-m)**2).sum(); t2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())); W=1/(v+t2); m=(W*z).sum()/W.sum(); se=np.sqrt(max((W*(z-m)**2).sum()/(k-1),1e-12)/W.sum()); se_c=np.sqrt(1/W.sum()); c=T.ppf(.975,k-1); pi=T.ppf(.975,max(k-2,1))*np.sqrt(t2+max(se,se_c)**2)
    return dict(k=k,rho=np.tanh(m),lo=np.tanh(m-c*max(se,se_c)),hi=np.tanh(m+c*max(se,se_c)),lo_hk=np.tanh(m-c*se),hi_hk=np.tanh(m+c*se),tau2=t2,I2=100*max(0,(Q-(k-1))/Q) if Q>0 else 0.,Q=Q,p_Q=chi2.sf(Q,k-1),pi_lo=np.tanh(m-pi),pi_hi=np.tanh(m+pi),m=m)
def synth(d,x,pairs=False,phylo=False,minn=4,null=True,n=N):
    d=d.dropna(subset=[] if phylo else [x]); P=[(l,h.taxon_key.values,h.q.values) for (l,_),h in d.groupby(['landscape_id','panel_id']) if len(h)>=minn and np.ptp(h.q.values)>0 and (phylo or h[x].nunique()>1)]; S=np.unique(np.concatenate([k for _,k,_ in P])); ix=pd.Index(S); K=cm.cov_of(S); v=None if phylo else d.groupby('taxon_key')[x].first()[S].values.astype(float); F=sorted({l for l,_,_ in P}); sh=np.array([rng.permutation(len(S)) for _ in range(n)]) if null else None; bm=None
    if null and not phylo:
        bm=rng.standard_normal((n,len(S)))@np.linalg.cholesky(K+1e-8*np.eye(len(S))).T
        if set(np.unique(v))<={0.,1.}: bm=(Rk(bm)>len(S)-v.sum()).astype(float)
    def z_of(kind):
        out={f:[] for f in F}
        for l,k,y in P:
            i=ix.get_indexer(k); a,b=np.triu_indices(len(k),1)
            if phylo: o=np.arange(len(S))[None] if kind=='o' else sh; X=-K[o[:,i[a]],o[:,i[b]]]; Y=np.abs(y[a]-y[b])
            else: V=(v[None] if kind=='o' else v[sh] if kind=='s' else bm)[:,i]; X=np.abs(V[:,a]-V[:,b]) if pairs else V; Y=np.abs(y[a]-y[b]) if pairs else y
            out[l].append((np.arctanh(np.clip(C(Rk(X))@C(Rk(Y)[None])[0],-.97,.97)),max(len(k)-3,1)))
        return np.array([sum(z*w for z,w in out[f])/sum(w for _,w in out[f]) for f in F]),np.array([np.mean([w for _,w in out[f]]) for f in F],float)
    z,w=z_of('o'); z=z[:,0]; r=model(z,1.06/w) if len(F)>2 else dict(k=len(F),rho=np.tanh((z*w).sum()/w.sum())); r['species']=len(S); r['records']=float(d[d.landscape_id.isin(F)&d.taxon_key.isin(S)].n.sum()); r['positive']=int((z>0).sum()); r['F']=pd.DataFrame(dict(forest=F,rho=np.tanh(z),z=z,w=w,species=[int(d[d.landscape_id==f].taxon_key.nunique()) for f in F]))
    if null:
        ob=(z*w).sum()/w.sum(); q=lambda Z:(1+(np.abs((Z*w[:,None]).sum(0)/w.sum())>=abs(ob)-1e-12).sum())/(n+1); r['p_shuffle']=q(z_of('s')[0]); r['p_tree']=np.nan if phylo else q(z_of('b')[0])
    return r
def repeat(d,mn=5,n=1999):
    g=d.groupby(['landscape_id','taxon_key']).q.mean().unstack(0); F=list(g.columns); V=g.values; pr=[]
    for i in range(len(F)):
        for j in range(i):
            k=np.isfinite(V[:,i])&np.isfinite(V[:,j])
            if k.sum()>=mn and np.ptp(V[k,i])>0 and np.ptp(V[k,j])>0: pr.append((i,j,np.where(k)[0]))
    R=[Rk(V[k,i]) for i,j,k in pr]; Q=[Rk(V[k,j]) for i,j,k in pr]; w0=np.array([len(k)-3 for _,_,k in pr],float); zz=lambda per:np.array([np.arctanh(np.clip(np.corrcoef(a,rng.permutation(b) if per else b)[0,1],-.97,.97)) for a,b in zip(R,Q)]); z=zz(False); m=(z*w0).sum()/w0.sum(); nu=np.array([(zz(True)*w0).sum()/w0.sum() for _ in range(n)]); use=sorted({i for p in pr for i in p[:2]}); I=np.array([p[0] for p in pr]); J=np.array([p[1] for p in pr]); bs=[]
    for _ in range(1999): c=np.bincount(rng.choice(use,len(use)),minlength=len(F)); ww=w0*c[I]*c[J]; bs.append((z*ww).sum()/ww.sum() if ww.sum()>0 else np.nan)
    return dict(k=len(use),rho=np.tanh(m),lo=np.tanh(np.nanquantile(bs,.025)),hi=np.tanh(np.nanquantile(bs,.975)),species=int((np.isfinite(V[:,use]).sum(1)>1).sum()),pairs=len(pr),positive=int((z>0).sum()),p_shuffle=(1+(np.abs(nu)>=abs(m)).sum())/(n+1),p_tree=np.nan)
B=synth(PH,'bone'); BA=synth(CAP,'bone'); V=synth(REC,'voice')
rows=[]
def add(q,g,name,r): rows.append(dict(question=q,group=g,name=name,**{k:v for k,v in r.items() if k!='F'}))
add('trait','phyllostomids, captures','bone',B); add('trait','all bats, captures','bone',BA); add('trait','insect-eaters, recordings','voice',V)
add('order','captures','order repeats',repeat(CAP)); add('order','recordings, insect-eaters','order repeats',repeat(REC))
add('kinship','captures','distant relatives differ more',synth(CAP,None,phylo=True)); add('kinship','recordings, insect-eaters','distant relatives differ more',synth(REC,None,phylo=True))
for x in('voice','ar','wl','mass','fa','plant','fruit'): add('other','phyllostomids, captures',x,synth(PH,x,n=4999))
for x in('bone','ar','wl','mass','fa','open'): add('other','insect-eaters, recordings',x,synth(REC,x,n=4999))
add('spacing','phyllostomids, captures','bone distance and gap',synth(PH,'bone',pairs=True,n=4999)); add('spacing','insect-eaters, recordings','voice distance and gap',synth(REC,'voice',pairs=True,n=4999))
R=pd.DataFrame(rows); R['p']=R[['p_shuffle','p_tree']].max(axis=1); o=np.argsort(R.p.values); h=np.empty(len(R)); m=0
for i,j in enumerate(o): m=max(m,min(1,R.p.values[j]*(len(R)-i))); h[j]=m
R['p_holm']=h; R.to_csv('results/synthesis.csv',index=False); B['F'].to_csv('results/forest_bone_phyllostomids.csv',index=False); BA['F'].to_csv('results/forest_bone_all.csv',index=False); V['F'].to_csv('results/forest_voice.csv',index=False)
pd.set_option('display.width',260); print(R[['question','group','name','k','species','records','positive','rho','lo','hi','pi_lo','pi_hi','I2','p_shuffle','p_tree','p_holm']].round(3).to_string())
# robustness
O=[]
def ro(s,l,d,x,**k):
    r=synth(d,x,n=1999,**k); O.append(dict(set=s,check=l,**{a:r.get(a) for a in('k','species','positive','rho','lo','hi','p_shuffle','p_tree')}))
def nomass(d,x):
    q=d.drop_duplicates('taxon_key').dropna(subset=[x,'mass']).set_index('taxon_key'); a=C(Rk(q[x].values)[None])[0]; b=C(Rk(q.mass.values)[None])[0]; return d.assign(_r=d.taxon_key.map(pd.Series(a-(a@b)*b,q.index)))
late=['BCI','Iwokrama','Pakitza','San_Rafael','Yurubi']; atl=['Carlos_Botelho','Guaribas_SEMA3','MorroSaoPedro','PedrasGrandes','RioDoce','SaltoMorato','Paranapiacaba','Morro_do_Elefante']; EU=['Aargau','Apennines','Bavarian','Belarus','Limousin','Thayatal']
for s,d,x in(('bone',PH,'bone'),('voice',REC,'voice')):
    ro(s,'main',d,x); ro(s,'10+ records per species',d[(d.n>=10)|d.n.isna()],x); ro(s,'6+ species per forest',d,x,minn=6); ro(s,'body mass removed',nomass(d,x),'_r'); ro(s,'31 paired forests only',d[d.origin=='database, 31 paired forests'],x)
    if s=='bone': ro(s,'five forests never used before',d[d.landscape_id.isin(late)],x); ro(s,'fruit-eaters only',d[d.guild=='fruit'],x); ro(s,'other diets',d[d.guild!='fruit'],x); ro(s,'without Artibeus, Dermanura, Carollia',d[~d.taxon_key.str.contains('^(?:artibeus|dermanura|carollia)_')],x); ro(s,'Atlantic Forest',d[d.landscape_id.isin(atl)],x); ro(s,'Amazon and others',d[~d.landscape_id.isin(atl)],x); ro(s,'families other than Phyllostomidae',CAP[CAP.family!='Phyllostomidae'],x)
    else: ro(s,'Europe',d[d.landscape_id.isin(EU)],x); ro(s,'Americas',d[~d.landscape_id.isin(EU)],x); ro(s,'without Myotis',d[~d.taxon_key.str.startswith('myotis_')],x); ro(s,'aerial hawkers only',d[d.guild=='aerial'],x)
O=pd.DataFrame(O); O.to_csv('results/robustness.csv',index=False); print(O.round(3).to_string())
E=[]
for s,r in(('bone',B),('voice',V)):
    f=r['F']; z,w=f.z.values,f.w.values; se=np.sqrt(1.06/w); X=np.c_[np.ones(len(z)),se]; W=w/1.06; A=np.linalg.inv((X.T*W)@X); be=A@(X.T*W)@z; res=z-X@be; s2=(W*res**2).sum()/(len(z)-2); t=be[1]/np.sqrt(A[1,1]*max(s2,1)); lf=[np.tanh((np.delete(z,i)*np.delete(w,i)).sum()/np.delete(w,i).sum()) for i in range(len(z))]; big=f[f.species>=np.median(f.species)]; E.append(dict(set=s,egger_slope=be[1],egger_p=2*T.sf(abs(t),len(z)-2),precise_intercept=np.tanh(be[0]),drop_one_min=min(lf),drop_one_max=max(lf),larger_half=np.tanh((big.z*big.w).sum()/big.w.sum()),smaller_half=np.tanh((f.drop(big.index).z*f.drop(big.index).w).sum()/f.drop(big.index).w.sum())))
E=pd.DataFrame(E); E.to_csv('results/small_study.csv',index=False); print(E.round(3).to_string())
print(B['F'].round(2).to_string()); print(V['F'].round(2).to_string())
