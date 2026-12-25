"""python3 run.py : see PLAN.md. Reuses the definitions of ../meta_v1/analyse.py."""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H+'/../meta_v1')
src=open('analyse.py').read().split("B=synth(PH,'bone')")[0]; exec(src)
from itertools import combinations
rng=np.random.default_rng(251225); G=pd.read_csv(H+'/inputs/site_temperature.csv').set_index('landscape_id'); n=9999
t=pd.read_csv(H+'/inputs/db_species_range_temperature.csv'); t.index=t.concept_key.str.lower().str.replace(' ','_')
for d in(D,): d['range_temp']=pd.to_numeric(d.taxon_key.map(t.m)); d['range_width']=pd.to_numeric(d.taxon_key.map(t.s))
CAP=D[D.method=='capture']; PH=CAP[CAP.family=='Phyllostomidae']; REC=D[(D.method=='acoustic')&(D.invertebrate_diet.fillna(100)>=90)&~D.high_duty&(D.landscape_id!='Greensboro')]
O=[]
def wls(z,x,w): x=x-(w*x).sum()/w.sum(); return (w*x*z).sum()/(w*x*x).sum()
def reg(f,col,name,drop=()):
    f=f[~f.forest.isin(drop)].assign(T=f.forest.map(G[col])).dropna(subset=['T']); z,x,w=f.z.values,f['T'].values,f.w.values; b=wls(z,x,w); nu=np.array([wls(z,rng.permutation(x),w) for _ in range(n)]); p=(1+(abs(nu)>=abs(b)-1e-12).sum())/(n+1)
    xc=x-(w*x).sum()/w.sum(); se=np.sqrt(max(1.06,(w*(z-(w*z).sum()/w.sum()-b*xc)**2).sum()/(len(z)-2))/(w*xc*xc).sum()); hi=x>=np.median(x); m=lambda k:np.tanh((z[k]*w[k]).sum()/w[k].sum())
    O.append(dict(test=name,T=col,k=len(f),value=b,lo=b-T.ppf(.975,len(z)-2)*se,hi=b+T.ppf(.975,len(z)-2)*se,p=p,note=f'cooler half {m(~hi):.2f}, warmer half {m(hi):.2f}, T {x.min():.0f} to {x.max():.0f}')); return f
fb=synth(PH,'bone',null=False)['F']; fv=synth(REC,'voice',null=False)['F']; fb.to_csv(H+'/results/forest_bone.csv',index=False); fv.to_csv(H+'/results/forest_voice.csv',index=False)
for col in('T','T_grid'): reg(fb,col,'1 bone effect, per degree (Fisher z)'); reg(fv,col,'2 voice effect, per degree (Fisher z)')
reg(fb,'T','1 without Mocoa',['Mocoa']); atl=['Carlos_Botelho','Guaribas_SEMA3','MorroSaoPedro','PedrasGrandes','RioDoce','SaltoMorato']; reg(fb,'T','1 without Atlantic Forest',atl); reg(fv,'T','2 Europe only',['Amana','BDFFP','Nouragues','Redwood_CA'])
def similarity(d,col,name):
    g=d[d.landscape_id.isin(G.index)].groupby(['landscape_id','taxon_key']).q.mean().unstack(0); F=list(g.columns); V=g.values; P=[]
    for i,j in combinations(range(len(F)),2):
        k=np.isfinite(V[:,i])&np.isfinite(V[:,j])
        if k.sum()>=5 and np.ptp(V[k,i])>0 and np.ptp(V[k,j])>0: P.append((i,j,np.arctanh(np.clip(np.corrcoef(rankdata(V[k,i]),rankdata(V[k,j]))[0,1],-.97,.97)),k.sum()-3))
    I,J,z,w=map(np.array,zip(*P)); use=sorted(set(I)|set(J)); T0=G.loc[F,col].values; la,lo=np.radians(G.loc[F,'lat'].values),np.radians(G.loc[F,'lon'].values); km=6371*np.arccos(np.clip(np.sin(la[I])*np.sin(la[J])+np.cos(la[I])*np.cos(la[J])*np.cos(lo[I]-lo[J]),-1,1)); lk=np.log(km+50)
    def st(Tx,part):
        x=abs(Tx[I]-Tx[J]); W=w/w.sum(); c=lambda v:v-(W*v).sum(); x,y=c(x),c(z)
        if part: q=c(lk); x=x-(W*x*q).sum()/(W*q*q).sum()*q; y=y-(W*y*q).sum()/(W*q*q).sum()*q
        return (W*x*y).sum()/np.sqrt((W*x*x).sum()*(W*y*y).sum())
    for part in(False,True):
        ob=st(T0,part); nu=[]
        for _ in range(n): Tx=T0.copy(); Tx[use]=T0[rng.permutation(use)]; nu.append(st(Tx,part))
        near=abs(T0[I]-T0[J])<=np.median(abs(T0[I]-T0[J])); O.append(dict(test=name+(', distance removed' if part else ''),T=col,k=len(use),value=ob,p=(1+(abs(np.array(nu))>=abs(ob)).sum())/(n+1),note=f'{len(P)} pairs; similar T {np.tanh((z*w)[near].sum()/w[near].sum()):.2f}, different T {np.tanh((z*w)[~near].sum()/w[~near].sum()):.2f}'))
for col in('T','T_grid'): similarity(CAP,col,'3 order similarity, captures'); similarity(REC,col,'3 order similarity, recordings')
def spread(d,col,name,drop=()):
    r=[]
    for (l,p),h in d[(d.origin=='database, 31 paired forests')&d.landscape_id.isin(G.index)&~d.landscape_id.isin(drop)].groupby(['landscape_id','panel_id']):
        if len(h)>=4: r.append((l,h.q.var()-(h.q*(1-h.q)/(h.n-1)).mean(),len(h),h.q.mean()))
    r=pd.DataFrame(r,columns=['f','v','m','q']).groupby('f').mean(); y=np.sqrt(r.v.clip(lower=0)).values; x=G.loc[r.index,col].values; c=lambda a,b:np.corrcoef(rankdata(a),rankdata(b))[0,1]; ob=c(x,y); nu=np.array([c(rng.permutation(x),y) for _ in range(n)]); O.append(dict(test=name,T=col,k=len(r),value=ob,p=(1+(abs(nu)>=abs(ob)-1e-12).sum())/(n+1),note=f'spread {100*y.min():.0f} to {100*y.max():.0f} points; mean share vs T {c(x,r.q.values):+.2f}')); r.assign(T=x,spread=y).to_csv(H+f"/results/spread_{'captures' if 'capt' in name else 'recordings'}.csv")
for col in('T','T_grid'): spread(CAP,col,'4 spread among species, captures'); spread(REC,col,'4 spread among species, recordings')
for d,g in((PH,'phyllostomids, captures'),(CAP,'all bats, captures'),(REC,'insect-eaters, recordings')):
    for x,l in(('range_temp','warm range'),('range_width','wide thermal range')):
        r=synth(d,x,n=n); O.append(dict(test=f'5 {l}, {g}',T='species range',k=r['k'],value=r['rho'],lo=r['lo'],hi=r['hi'],p=max(r['p_shuffle'],r['p_tree']),note=f"{r['species']} species; {r['positive']}/{r['k']} positive; shuffle {r['p_shuffle']:.4f}, tree {r['p_tree']:.4f}"))
O=pd.DataFrame(O); main=(O['T'].isin(['T','species range']))&~O.test.str.contains('without|only|distance removed|all bats'); p=O.p[main].sort_values(); O.loc[p.index,'holm']=np.minimum(1,np.maximum.accumulate(p.values*np.arange(len(p),0,-1))); O.to_csv(H+'/results/tests.csv',index=False); pd.set_option('display.width',260,'display.max_colwidth',95); print(O.round(4).to_string())
