"""python3 run.py -> results/. Needs ../voice_bone_v1 (traits, tree) and ../canopy_gap_v1/inputs/cells.csv."""
import pathlib,sys,json,itertools,numpy as np,pandas as pd
from scipy.stats import rankdata,norm
H=pathlib.Path(__file__).resolve().parent; sys.path.insert(0,str(H.parent/'voice_bone_v1')); import common as cm
SP=cm.SP; rng=np.random.default_rng(20261225); N=9999; R=lambda n:pd.read_csv(H/'inputs'/n)
rk=lambda a:np.apply_along_axis(rankdata,-1,np.asarray(a,float)); cz=lambda a:(lambda c:c/np.maximum(np.sqrt((c**2).sum(-1,keepdims=True)),1e-12))(a-a.mean(-1,keepdims=True)); rho=lambda a,b:float((cz(rk(a))*cz(rk(b))).sum(-1))
# --- Apennines
AB=R('apennines_bats.csv'); AP=R('apennines_plots.csv').set_index('plot'); mp={'Barbastella barbastellus':'barbastella_barbastellus','Eptesicus serotinus':'eptesicus_serotinus','Hypsugo savii':'hypsugo_savii','Myotis cf bechsteinii':'myotis_bechsteinii','Myotis cf mystacinus':'myotis_mystacinus','Myotis crypticus':'myotis_nattereri','Myotis myotis/blythii':'myotis_myotis','Nyctalus leisleri':'nyctalus_leisleri','Nyctalus noctula':'nyctalus_noctula','Pipistrellus kuhlii/nathusii':'pipistrellus_kuhlii','Pipistrellus pipistrellus':'pipistrellus_pipistrellus','Pipistrellus pygmaeus':'pipistrellus_pygmaeus','Plecotus cf auritus':'plecotus_auritus','Plecotus cf austriacus':'plecotus_austriacus','Tadarida teniotis':'tadarida_teniotis'}
AB['k']=AB.taxon_original.map(mp); AB=AB.dropna(subset=['k']); kn=['pipistrellus_kuhlii','pipistrellus_nathusii']; trA=pd.DataFrame(dict(lb=SP.lb,pf=-SP.lp)).reindex(sorted(set(AB.k))); trA.loc['pipistrellus_kuhlii']=[SP.lb[kn].mean(),-SP.lp[kn].mean()]; famA=None
YA=AB.assign(n=AB.ground+AB.canopy).pivot(index='k',columns='plot',values='n')
# --- Kilimanjaro
KP=R('kilimanjaro_plots.csv').set_index('plot'); KT=R('kilimanjaro_traits.csv').set_index('Sonotype'); YK=R('kilimanjaro_bats.csv').pivot(index='Sonotype',columns='plot',values='activity').loc[KT.index]; trK=pd.DataFrame(dict(pf=-np.log(KT.peak_khz),lb=-np.log(KT.band_khz),lr=KT.lr))
for k,f in zip(KT.taxon_key,KT.family): cm.fams[k]=f; 
low=KP.index[KP.habitat.isin(['mai','sav','sun','cof','hom','gra','flm'])]; assert len(low)==34
def region(Y,x,tr,name,minrec=5,z=None,keys=None,drop=()):
    """species x plot records, openness x, trait; z = covariate removed on ranks"""
    P=[p for p in x.index if p in Y.columns]; Y=Y[P]; k=[s for s in Y.index if Y.loc[s].sum()>=minrec and np.isfinite(tr.get(s,np.nan)) and s not in drop]; Y=Y.loc[k].values.astype(float); x=x[P].values.astype(float); t=tr[k].values
    y=rk(Y); y=y-y.mean(1,keepdims=True); r=rankdata(x); r=r-r.mean()
    if z is not None: q=rankdata(z[P].values); q=q-q.mean(); q=q/np.sqrt(q@q); y=y-np.outer(y@q,q); r=r-(r@q)*q
    y=y/np.maximum(np.sqrt((y**2).sum(1,keepdims=True)),1e-12); r=r/np.sqrt(r@r); return dict(name=name,k=k,t=t,y=y,r=r,O=y@r,keys=[keys.get(s,s) if keys is not None else s for s in k])
def test(regs,n=N):
    o=np.array([rho(g['t'],g['O']) for g in regs]); A=[];B=[];C=[]
    for g in regs:
        cO=cz(rk(g['O'])); ct=cz(rk(g['t'])); m=len(g['k']); L=np.linalg.cholesky(cm.cov_of(g['keys'])+1e-8*np.eye(m))
        A.append((cz(rk(np.array([rng.permutation(g['t']) for _ in range(n)])))@cO)); B.append(cz(rk(rng.standard_normal((n,m))@L.T))@cO); C.append(cz(rk(np.array([rng.permutation(g['r']) for _ in range(n)])@g['y'].T))@ct)
    P=lambda Z,v:(1+(Z>=v-1e-12).sum())/(n+1); d=dict(stat=o.mean(),p_shuffle=P(np.mean(A,0),o.mean()),p_tree=P(np.mean(B,0),o.mean()),p_plots=P(np.mean(C,0),o.mean()))
    if len(regs)>1:
        for i,g in enumerate(regs): d.update({f"rho_{g['name']}":o[i],f"n_{g['name']}":len(g['k']),f"p_shuffle_{g['name']}":P(A[i],o[i]),f"p_tree_{g['name']}":P(B[i],o[i]),f"p_plots_{g['name']}":P(C[i],o[i])})
    else: d['n']=len(regs[0]['k'])
    return d
opA=AP['open']; opK=100-KP.cClosure; el=KP.elev; ky=KT.taxon_key
ap=lambda tr='lb',**a:region(YA,opA,trA[tr],'Apennines',**a); ki=lambda tr='pf',pl=low,x=opK,**a:region(YK,x[pl],trK[tr],'Kilimanjaro',z=el,keys=ky,**a)
out={}; g1,g2=ap(),ki(); out['H1 voice']=test([g1,g2]); gb=ki('lr'); out['H2 bone']=test([gb])
# --- H3
def fit(up,lo,plot,sp,v,off,ridge=.1,it=30):
    """returns coefficient of v; plot and species effects lightly shrunk"""
    n=up+lo; ok=n>0; up,n,plot,sp,v,off=up[ok],n[ok],plot[ok],sp[ok],v[ok],off[ok]; X=np.c_[np.eye(plot.max()+1)[plot],np.eye(sp.max()+1)[sp],v]; b=np.zeros(X.shape[1]); D=np.full(len(b),ridge); D[-1]=1e-3
    for _ in range(it):
        p=1/(1+np.exp(-(X@b+off))); g=X.T@(up-n*p)-D*b; HH=(X*(n*p*(1-p))[:,None]).T@X+np.diag(D); s=np.linalg.solve(HH,g); b+=np.clip(s,-3,3)
        if np.abs(s).max()<1e-8: break
    return b[-1]
z=lambda a:(a-a.mean())/a.std()
def h3A(n=N,tr='lb'):
    d=AB[AB.k.map(trA[tr]).notna()]; d=d[d.groupby('k').ground.transform('sum')+d.groupby('k').canopy.transform('sum')>=5]; s=pd.factorize(d.k)[0]; pl=pd.Index(AP.index).get_indexer(d['plot']); sv=trA[tr][pd.unique(d.k)]; sv=z(sv.values)[s]; o=z(AP['open'].values); f=lambda o:fit(d.canopy.values.astype(float),d.ground.values.astype(float),pl,s,sv*o[pl],np.zeros(len(d))); ob=f(o); nu=np.array([f(rng.permutation(o)) for _ in range(n)]); return dict(gamma=ob,p_less=(1+(nu<=ob+1e-12).sum())/(n+1),p_more=(1+(nu>=ob-1e-12).sum())/(n+1),species=int(s.max()+1),plots=len(o))
def h3B(tr='lb'):
    c=pd.read_csv(H.parent/'canopy_gap_v1/inputs/cells.csv'); c=c[(c.forest=='Belarus')&(c.height!='mid')]; t=SP.lb if tr=='lb' else -SP.lp; c=c[c.taxon_key.map(t).notna()]; c=c[c.groupby('taxon_key')['count'].transform('sum')>=5]; w=c.pivot_table(index=['plot','structure','taxon_key'],columns='height',values=['count','nights']).reset_index(); pt=pd.factorize(w['plot'])[0]; gap=(w['structure']=='gap').values.astype(float)-.5; unit=pd.factorize(w['plot']+w['structure'])[0]; s,u=pd.factorize(w['taxon_key']); sv=z(t[u].values)[s]; up,lo=w[('count','high')].values.astype(float),w[('count','low')].values.astype(float); off=np.log(w[('nights','high')]/w[('nights','low')]).values
    f=lambda sg:fit(up,lo,unit,s,sv*gap*sg[pt],off); ob=f(np.ones(8)); nu=np.array([f(np.array(q)) for q in itertools.product([1,-1],repeat=8)]); return dict(gamma=ob,p_less=(nu<=ob+1e-9).mean(),p_more=(nu>=ob-1e-9).mean(),species=len(u),plots=8)
a,b=h3A(),h3B(); zz=(norm.isf(a['p_less'])+norm.isf(min(b['p_less'],1-1/512)))/2**.5; out['H3 height']=dict(apennines=a,belarus=b,p_combined=float(norm.sf(zz)))
p={'H1 voice':max(out['H1 voice'][k] for k in('p_shuffle','p_tree','p_plots')),'H2 bone':max(out['H2 bone'][k] for k in('p_shuffle','p_tree','p_plots')),'H3 height':out['H3 height']['p_combined']}; m=0
for i,(k,v) in enumerate(sorted(p.items(),key=lambda q:q[1])): m=max(m,min(1,v*(3-i))); out[k]['p_max']=v; out[k]['p_holm']=m
print(json.dumps(out,indent=1,default=float)); json.dump(out,open(H/'results/main.json','w'),indent=1,default=float)
sp=pd.concat([pd.DataFrame(dict(region=g['name'],trait=t,species=g['k'],value=g['t'],O=g['O'],records=[(YA if g['name']=='Apennines' else YK[low]).loc[s].sum() for s in g['k']])) for g,t in((g1,'-log bandwidth'),(g2,'-log peak'),(gb,'log digit ratio'))]); sp.to_csv(H/'results/species.csv',index=False); print(sp.round(2).to_string())
# --- sensitivity
S=[]; add=lambda l,regs:S.append(dict(check=l,**test(regs,1999))); allp=KP.index; fo=KP.index[KP.habitat.isin(['flm','foc','fod','fpd','fpo','fer'])]; mol=list(KT.index[KT.family=='Molossidae']); hK=-KP.cHeight; hA=-AP.stand_tree_height_m
for mr in(1,10): add(f'H1 min {mr}',[ap(minrec=mr),ki(minrec=mr)]); add(f'H2 min {mr}',[ki('lr',minrec=mr)])
add('H1 peak frequency in both',[ap('pf'),ki()]); add('H1 bandwidth in both',[ap(),ki('lb')]); add('H1 all 64 plots',[ap(),ki(pl=allp)]); add('H2 all 64 plots',[ki('lr',pl=allp)]); add('H1 Kilimanjaro forest plots',[ki(pl=fo)]); add('H2 forest plots',[ki('lr',pl=fo)]); add('H1 low canopy height in place of openness',[region(YA,hA,trA.lb,'Apennines'),ki(x=hK)]); add('H2 low canopy height',[ki('lr',x=hK)]); add('H1 without molossids',[ap(),ki(drop=mol)]); add('H2 without molossids',[ki('lr',drop=mol)])
S=pd.DataFrame(S); S.to_csv(H/'results/sensitivity.csv',index=False); print(S[['check','stat','p_shuffle','p_tree','p_plots','n','rho_Apennines','n_Apennines','rho_Kilimanjaro','n_Kilimanjaro']].round(3).to_string())
L=[]
for g,nm in((g1,'Apennines voice'),(g2,'Kilimanjaro voice'),(gb,'Kilimanjaro bone')):
    v=[rho(np.delete(g['t'],i),np.delete(g['O'],i)) for i in range(len(g['k']))]; L.append(dict(set=nm,left='species',low=min(v),at=g['k'][int(np.argmin(v))],high=max(v)))
for nm,f,pls in(('Apennines voice',lambda q:region(YA,opA.drop(q),trA.lb,'A'),opA.index),('Kilimanjaro voice',lambda q:region(YK,opK[low].drop(q),trK.pf,'K',z=el,keys=ky),low),('Kilimanjaro bone',lambda q:region(YK,opK[low].drop(q),trK.lr,'K',z=el,keys=ky),low)):
    v=[rho(g['t'],g['O']) for g in(f(q) for q in pls)]; L.append(dict(set=nm,left='plot',low=min(v),at=pls[int(np.argmin(v))],high=max(v)))
L=pd.DataFrame(L); L.to_csv(H/'results/leave_one_out.csv',index=False); print(L.round(2).to_string()); q=dict(apennines_peak=h3A(1999,'pf'),belarus_peak=h3B('pf')); json.dump(q,open(H/'results/H3_peak_frequency.json','w'),indent=1,default=float); print(q)
