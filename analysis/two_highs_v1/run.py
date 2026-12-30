"""python3 run.py : see PLAN.md"""
import os; HERE3=os.path.dirname(os.path.abspath(__file__)); TR_=os.path.join(HERE3,'../tool_roles_v1'); src=open(os.path.join(TR_,'run.py')).read().split("T0=t.copy()")[0].replace('os.path.dirname(os.path.abspath(__file__))','TR_',1); exec(src); RES=os.path.join(HERE3,'results')
TT=pd.DataFrame(dict(finger=np.log(t.digit3_over_digit5),aspect=np.log(t.aspect_ratio),loading=np.log(t.wing_loading_N_m2),mass=np.log(t.mass_g),voice=-np.log(t.peak_frequency_khz))); fam_=fam.reindex(TT.index); inv=t.diet_invertebrate_pct; hd=lambda k:(fam_.get(k) in HD) or (k in HDS); TN=list(TT.columns)
A=x[(x.method=='capture')&(x.key.map(fam_)=='Phyllostomidae')][['landscape_id','key','y','n']].rename(columns={'landscape_id':'region'}); B=x[(x.method=='acoustic')&(x.key.map(inv).fillna(100)>=90)&~x.key.map(hd)][['landscape_id','key','y','n']].rename(columns={'landscape_id':'region'})
R0=pd.read_csv('../voice_open_v1/results/all_rows.csv'); R0=R0[~R0.key.str.contains('+',regex=False)]; C=R0[R0.kind=='above canopy'][['region','key','y','n']]; Dg=R0[R0.kind=='gap'][['region','key','y','n']]
RAW=pd.read_csv('../complete_v1/inputs/surveys.csv'); RAW['key']=RAW.taxon_key.map(KY).fillna(RAW.taxon_key); lo_=lambda q:np.log(np.clip(q,.01,.99)/(1-np.clip(q,.01,.99)))
def extra(l): h=RAW[(RAW.landscape_id==l)&(RAW.method=='acoustic')&RAW.q.notna()].groupby('key').q.mean().reset_index(); h=h[(h.key.map(inv).fillna(100)>=90)&~h.key.map(hd)]; return pd.DataFrame(dict(region=l,key=h.key,y=lo_(h.q),n=np.nan))
Nou=B[B.region=='Nouragues']; B=pd.concat([B[~B.region.isin(['Nouragues','Bavarian','Greensboro'])],extra('Limousin')],ignore_index=True); C=pd.concat([C,Nou],ignore_index=True)
PL=dict(A=A,B=B,C=C,D=Dg); PL['E']=pd.concat([B,extra('Redwood_CA')],ignore_index=True)
def zz(d,V,ix,tr,ctrl=None,minn=4):
    o=[]; w=[]; reg=[]
    for r,h in d.groupby('region'):
        k=ix.get_indexer(h.key); ok=k>=0; X=V[:,np.where(ok,k,0)]; 
        if ctrl is not None: c0=TT[ctrl].reindex(h.key).values; ok&=np.isfinite(c0)
        if ok.sum()<minn+(ctrl is not None): continue
        a=C1(Rk(X[:,ok])); b=C1(Rk(h.y.values[ok][None]))
        if ctrl is not None: c_=C1(Rk(c0[ok][None])); a=C1(a-(a@c_.T)*c_); b=C1(b-(b@c_.T)*c_)
        o.append(np.arctanh(np.clip(a@b[0],-.97,.97))); w.append(ok.sum()-3-(ctrl is not None)); reg.append((r,int(ok.sum())))
    return np.array(o),np.maximum(np.array(w,float),1),reg
def C1(a): a=a-a.mean(-1,keepdims=True); return a/np.maximum(np.sqrt((a*a).sum(-1,keepdims=True)),1e-12)
m_=lambda o,w:(o*w[:,None]).sum(0)/w.sum()
def test(places,tr,n=9999,ctrl=None,keep=None,seed=1):
    """pooled correlation in each place and first-minus-second difference, same null draws in both"""
    ds=[PL[p] if keep is None else PL[p][PL[p].key.isin(keep)] for p in places]; sp=sorted({k for d in ds for k in d.key if np.isfinite(TT[tr].get(k,np.nan))}); ix=pd.Index(sp); v=TT[tr].reindex(sp).values.astype(float); g=np.random.default_rng(seed)
    Lc=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sp]))+1e-6*np.eye(len(sp))); VV=dict(obs=v[None],shuffle=v[np.array([g.permutation(len(sp)) for _ in range(n)])],tree=g.standard_normal((n,len(sp)))@Lc.T); S_={}
    for q,V in VV.items(): S_[q]=[]; 
    info=[]
    for d in ds:
        for q,V in VV.items():
            o,w,reg=zz(d,V,ix,tr,ctrl); S_[q].append(m_(o,w) if len(w) else np.full(len(V),np.nan))
            if q=='obs': info.append((o[:,0] if len(w) else np.array([]),w,reg))
    out=dict(trait=tr,control=ctrl or ''); P=lambda a,z:(1+(np.abs(z-z.mean())>=abs(a-z.mean())-1e-12).sum())/(len(z)+1)
    for p,i in zip(places,range(len(ds))): o=S_['obs'][i][0]; out.update({p:np.tanh(o),p+'_P':max(P(o,S_['shuffle'][i]),P(o,S_['tree'][i])),p+'_regions':len(info[i][1]),p+'_species':len({k for k in ds[i].key if k in ix})})
    if len(ds)==2:
        o=S_['obs'][0][0]-S_['obs'][1][0]; se=np.sqrt(sum(max(1/w.sum()*1.06,((w*(z-(w*z).sum()/w.sum())**2).sum()/max(len(w)-1,1))/w.sum()) for z,w,_ in info)); out.update(diff_z=o,lo=o-1.96*se,hi=o+1.96*se,P_shuffle=P(o,S_['shuffle'][0]-S_['shuffle'][1]),P_tree=P(o,S_['tree'][0]-S_['tree'][1])); out['P']=max(out['P_shuffle'],out['P_tree'])
    return out,info
pd.set_option('display.width',250); print({p:(d.region.nunique(),d.key.nunique()) for p,d in PL.items()}); print('species in both B and C',len(set(B.key)&set(C.key)),sorted(set(B.key)&set(C.key)))
print('== one place at a time'); O=[test([p],tr)[0]|dict(place=p) for p in 'ABCD' for tr in TN]; Q=pd.DataFrame([dict(place=r['place'],trait=r['trait'],rho=r[r['place']],P=r[r['place']+'_P'],regions=r[r['place']+'_regions'],species=r[r['place']+'_species']) for r in O]); print(Q.pivot(index='trait',columns='place',values='rho').reindex(TN).round(2).to_string()); print(Q.pivot(index='trait',columns='place',values='P').reindex(TN).round(4).to_string()); print(Q.pivot(index='trait',columns='place',values='species').reindex(TN).to_string()); print(Q.pivot(index='trait',columns='place',values='regions').reindex(TN).to_string()); Q.to_csv(RES+'/places.csv',index=False)
print('== C - B, same group'); E=[]
for tr in TN: r,info=test(['C','B'],tr); E.append(r|dict(sample='all'))
print(pd.DataFrame(E)[['trait','C','B','diff_z','lo','hi','P_shuffle','P_tree','P']].round(3).to_string())
p=[E[TN.index('loading')]['P'],E[TN.index('finger')]['P']]; print('MAIN loading C-B P %.4f, finger B-C P %.4f; Holm %.4f %.4f'%(p[0],p[1],*( (min(1,2*p[0]),max(min(1,2*p[0]),p[1])) if p[0]<=p[1] else (max(min(1,2*p[1]),p[0]),min(1,2*p[1])))))
pp=np.array([e['P'] for e in E]); oo=pp.argsort(); hh=np.zeros(5); mm=0
for a_,b_ in enumerate(oo): mm=max(mm,min(1,pp[b_]*(5-a_))); hh[b_]=mm
print('Holm over the five differences',dict(zip(TN,hh.round(3))))
full=set(TT.dropna().index); both=set(B.key)&set(C.key)
for nm,kp in(('complete traits',full),('species in both',both)):
    for tr in TN: E.append(test(['C','B'],tr,n=1999,keep=kp)[0]|dict(sample=nm))
for ct in('voice','mass'):
    for tr in TN:
        if tr!=ct: E.append(test(['C','B'],tr,n=1999,ctrl=ct)[0]|dict(sample=ct+' held'))
for tr in TN: E.append({(k.replace('E','B') if k[0]=='E' else k):v for k,v in test(['C','E'],tr,n=1999)[0].items()}|dict(sample='B with Redwood'))
for tr in TN: E.append({(k.replace('A','B') if k[0]=='A' else k):v for k,v in test(['C','A'],tr,n=1999)[0].items()}|dict(sample='C minus A (leaf-nosed)'))
E=pd.DataFrame(E); print(E[E['sample']!='all'][['sample','trait','C','C_species','B','B_species','diff_z','lo','hi','P']].round(3).to_string()); E.to_csv(RES+'/differences.csv',index=False)
for tr in TN:
    _,info=test(['C','B'],tr,n=99); print(tr,'by region C',[(r,round(float(np.tanh(z)),2),k) for (r,k),z in zip(info[0][2],info[0][0])],'B',[(r,round(float(np.tanh(z)),2),k) for (r,k),z in zip(info[1][2],info[1][0])])

# are the two heights one axis? species seen in both places (added after the result)
from scipy.stats import spearmanr
def pos(d):
    o=d.copy(); o['r']=o.groupby('region').y.rank(pct=True)-o.groupby('region').y.rank(pct=True).groupby(o.region).transform('mean'); return o.groupby('key').r.mean()
b,c_=pos(B[B.groupby('region').key.transform('size')>=4]),pos(C); k=sorted(set(b.index)&set(c_.index)); r=spearmanr(b[k],c_[k]); print('inside-forest rank against above-canopy rank, same species: rho %.2f P %.3f n %d'%(r[0],r[1],len(k)))
bb=pos(B[B.region.isin(['Aargau','Apennines','Belarus','Thayatal','Limousin'])]); k=sorted(set(bb.index)&set(c_.index)); r=spearmanr(bb[k],c_[k]); print('   European forests only: rho %.2f P %.3f n %d'%(r[0],r[1],len(k)))

print('== leave one region out (C-B, z)')
for tr in('mass','voice','finger','loading'):
    keepB,keepC=PL['B'],PL['C']; o=[]
    for p,r_ in [('B',q) for q in keepB.region.unique()]+[('C',q) for q in keepC.region.unique()]:
        PL['B'],PL['C']=(keepB[keepB.region!=r_],keepC) if p=='B' else (keepB,keepC[keepC.region!=r_]); e=test(['C','B'],tr,n=999)[0]; o.append((r_,round(e['diff_z'],2),round(e['P'],3)))
    PL['B'],PL['C']=keepB,keepC; print(tr,o)
