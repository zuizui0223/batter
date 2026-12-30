"""python3 run.py : see PLAN.md"""
import os,io,contextlib; HW=os.path.dirname(os.path.abspath(__file__)); F3=os.path.join(HW,'../fd_3d_v1'); src=open(os.path.join(F3,'run.py')).read().split("PH={'Phyllostomidae'}; A=run(")[0].replace('os.path.dirname(os.path.abspath(__file__))','F3',1)
with contextlib.redirect_stdout(io.StringIO()): exec(src)
os.chdir(HW); from scipy.stats import norm
G9=pd.read_csv('../trait_niche_map_v1/inputs/vegetation_196.csv').set_index('accepted_key'); N_['few_trees']=-G9.trees.where((G9.overlap>=10)&(G9.coverage>=.5)); p_,_v=position(table(KN,None)); N_['in_forest']=np.log(p_/(1-p_)); ab=PLX['C'].copy(); ab['r']=ab.groupby('region')[ycol].rank(pct=True); ab['r']-=ab.groupby('region').r.transform('mean'); N_['above_canopy']=ab.groupby('key').r.mean()
SIX=['mass','finger','aspect','loading','voice_low','voice_long']; BODY=SIX[:4]; AX=['rain','cold_winter','season','few_trees','plant_share','beetles','flies','moths','food_height','in_forest','above_canopy']; genus=lambda ks:np.array([k.split('_')[0] for k in ks])
nsc=lambda y:norm.ppf((rankdata(y)-.5)/len(y)); st=lambda X:(X-X.mean(0))/X.std(0)
def treeC(ks): K=cm.cov_of(np.array([back.get(k,k) for k in ks],dtype=object)); d=np.sqrt(np.diag(K)); return K/np.outer(d,d)
FR=[(a,b) for a in np.arange(0,1.0,.1) for b in np.arange(0,1.0,.1) if a+b<=.951]
def fitcv(y,KT,KC,groups,use):
    """marginal likelihood over variance shares (traits a, tree b, rest noise), constant mean; then predictions with each group left out"""
    n=len(y); best=None; one=np.ones(n)
    for a,b in FR:
        if ('t' not in use and a>0) or ('c' not in use and b>0): continue
        V=a*KT+b*KC+(1-a-b)*np.eye(n); L_=np.linalg.cholesky(V); W=np.linalg.inv(V); s=one@W@one; mu=(one@W@y)/s; e=y-mu; s2=(e@W@e)/(n-1); ll=-.5*((n-1)*np.log(s2)+2*np.log(np.diag(L_)).sum()+np.log(s))
        if best is None or ll>best[0]: best=(ll,a,b,W)
    _,a,b,W=best; Q=W-np.outer(W@one,one@W)/(one@W@one); r=Q@y; out={}
    for nm,g in groups.items():
        e=np.zeros(n); z=np.zeros(n)
        for u in np.unique(g):
            i=np.where(g==u)[0]
            if len(i)==n: return a,b,None
            e[i]=np.linalg.lstsq(Q[np.ix_(i,i)],r[i],rcond=None)[0]; z[i]=y[i]-y[g!=u].mean()
        out[nm]=(1-(e@e)/(z@z),y-e)
    return a,b,out
def conc(y,h,g): d=np.sign(y[:,None]-y[None]); q=np.sign(h[:,None]-h[None]); m=(g[:,None]!=g[None])&(d!=0)&np.triu(np.ones((len(y),)*2,bool),1); return ((d*q)[m]>0).mean()+.5*((d*q)[m]==0).mean()
def one_axis(ax,tr,B=999,only=None,seed=4):
    d=U[tr].join(N_[ax].rename('y')).dropna(); d=d[~d.index.duplicated()]; d=d if only is None else d.loc[d.index.intersection(only)]; ks=d.index.values; y=nsc(d.y.values.astype(float)); y=(y-y.mean())/y.std(); X=st(d[tr].values.astype(float)); KT=X@X.T/X.shape[1]; KC=treeC(ks); gs={'genus':genus(ks),'family':np.array([str(fam.get(k)) for k in ks])}; o=dict(axis=ax,traits='+'.join(tr) if len(tr)<4 else ('six' if len(tr)==6 else 'body'),species=len(ks),genera=len(set(gs['genus'])),families=len(set(gs['family'])))
    for nm,use in(('traits','t'),('relatives','c'),('both','tc')):
        a,b,r=fitcv(y,KT,KC,gs,use); 
        if r is None: r={'genus':fitcv(y,KT,KC,{'genus':gs['genus']},use)[2]['genus'],'family':(np.nan,None)}
        o[nm+'_genus']=r['genus'][0]; o[nm+'_family']=r['family'][0]; o[nm+'_order']=conc(y,r['genus'][1],gs['genus'])
        if nm=='traits': pred=r['genus'][1]
    if B:
        g=np.random.default_rng(seed); L_=np.linalg.cholesky(KC+1e-6*np.eye(len(ks))); C2=np.linalg.cholesky(np.corrcoef(X.T)+1e-9*np.eye(X.shape[1])); z=[[],[]]
        for _ in range(B):
            for q,Xn in enumerate((X[g.permutation(len(ks))],L_@g.standard_normal(X.shape)@C2.T)): Xn=st(Xn); z[q].append(fitcv(y,Xn@Xn.T/X.shape[1],KC,{'genus':gs['genus']},'t')[2]['genus'][0])
        o['P_shuffle'],o['P_tree']=[(1+(np.array(q)>=o['traits_genus']).sum())/(B+1) for q in z]; o['P']=max(o['P_shuffle'],o['P_tree'])
    return o,pd.DataFrame(dict(species=ks,axis=ax,seen=y,predicted=pred))
if __name__=='__main__':
    R_,PR=[],[]
    for ax in AX: o,p=one_axis(ax,BODY if ax=='food_height' else SIX); R_.append(o); PR.append(p); print({k:(round(v,3) if isinstance(v,float) else v) for k,v in o.items()},flush=True)
    T=pd.DataFrame(R_); p=T.P.values; i=p.argsort(); h=np.zeros(len(p)); k=0
    for a,b in enumerate(i): k=max(k,min(1,p[b]*(len(p)-a))); h[b]=k
    T['Holm']=h; T.to_csv('results/how_far.csv',index=False); pd.concat(PR).to_csv('results/predictions.csv',index=False); print('\nMAIN'); print(T[['axis','species','families','traits_genus','relatives_genus','both_genus','traits_family','traits_order','relatives_order','both_order','P','Holm']].round(3).to_string())
    print('\nwhich traits (genus hidden, R2)'); S_=[]
    for ax in AX:
        base=BODY if ax=='food_height' else SIX; only=U[base].dropna().index; r={'axis':ax}
        for nm,tr in [(q,[q]) for q in base]+([('calls',SIX[4:]),('body',BODY)] if len(base)==6 else []): r[nm]=one_axis(ax,tr,0,only)[0]['traits_genus']
        S_.append(r)
    S_=pd.DataFrame(S_); print(S_.round(2).to_string()); S_.to_csv('results/by_trait.csv',index=False)
    c_=U[SIX].dropna().index.intersection(N_[['rain','cold_winter','season','plant_share','in_forest']].dropna().index); print('\nthe same species for every axis:',len(c_)); print(pd.DataFrame([one_axis(a,SIX,499,c_)[0] for a in('rain','cold_winter','season','plant_share','in_forest')])[['axis','species','traits_genus','relatives_genus','both_genus','traits_order','P']].round(3).to_string())
