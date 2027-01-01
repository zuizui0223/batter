"""python3 run.py : see PLAN.md"""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE); from scipy.optimize import minimize_scalar
t=pd.read_csv('../../database/tables/traits.csv.gz').set_index('accepted_key'); f=pd.read_csv('../../database/tables/species.csv.gz').set_index('accepted_key').family; D=pd.read_csv('../digit_decomposition_v1/traits_direct.csv').set_index('accepted_key')
x=pd.DataFrame(dict(bone=D.ratio)).dropna(); x['low']=-np.log(t.peak_frequency_khz.reindex(x.index)); x['narrow']=-np.log(t.call_bandwidth_khz.reindex(x.index)); x['long']=np.log(t.call_duration_ms.reindex(x.index)); x['mass']=np.log(t.mass_g.reindex(x.index)); x['fam']=f.reindex(x.index); x['how']=t.foraging_group.reindex(x.index); x=x[~x.fam.isin(HD|{'Pteropodidae'})&~x.index.isin(HDS)]; P,I=x[x.fam=='Phyllostomidae'],x[x.fam!='Phyllostomidae']
def K(k): return cm.cov_of(np.array([back.get(a,a) for a in k]))
def white(Kx,l): w,V=l; return w,V
def fitl(y,X,w,V):
    """best lambda for y on X with covariance lK+(1-l)I; returns lambda, residual scale"""
    Y,Z=V.T@y,V.T@X
    def nll(l): d=l*w+1-l; W=1/d; b=np.linalg.solve((Z*W[:,None]).T@Z,(Z*W[:,None]).T@Y); r=Y-Z@b; n=len(y); return .5*(np.log(d).sum()+n*np.log((r*r*W).sum()/n))
    l=min([minimize_scalar(nll,bounds=(0,1),method='bounded').x,0.,1.],key=nll); d=l*w+1-l; return l,d
def pcor(a,b,C,w,V):
    """partial correlation of a and b given C: residuals of each under one shared lambda from the pair regression"""
    X=np.column_stack([np.ones(len(a))]+C); l,d=fitl(a,np.column_stack([X,b]),w,V); s=1/np.sqrt(d); Q=np.linalg.qr((V.T@X)*s[:,None])[0]; r=lambda y:(lambda u:u-Q@(Q.T@u))((V.T@y)*s); ra,rb=r(a),r(b); return ra@rb/np.sqrt((ra@ra)*(rb@rb)),l
def prep(d,cols): d=d.dropna(subset=cols); k=K(d.index); w,V=np.linalg.eigh(k); return d,np.maximum(w,1e-8),V
g=np.random.default_rng(1); nz=lambda n,p:n-3-p
def sims(d,a,b,ctrl,w,V,rho,n):
    """traits with their own lambda and variance, evolving with correlation rho"""
    X=np.column_stack([np.ones(len(d))]+[d[c].values for c in ctrl]); la,da=fitl(d[a].values,X,w,V); lb,db=fitl(d[b].values,X,w,V); C=[d[c].values for c in ctrl]; o=[]
    for _ in range(n): u,v=g.standard_normal((2,len(d))); v=rho*u+np.sqrt(1-rho**2)*v; o.append(pcor(V@(u*np.sqrt(da)),V@(v*np.sqrt(db)),C,w,V)[0])
    return np.array(o)
R=[]
def both(nm,b,ctrl=('mass',),A=P,B=I,n=2000,show=True):
    ctrl=list(ctrl); o=[]
    for d in(A,B): d,w,V=prep(d,['bone',b]+ctrl); r,l=pcor(d.bone.values,d[b].values,[d[c].values for c in ctrl],w,V); z=sims(d,'bone',b,ctrl,w,V,0,n) if n else np.zeros(1); o.append((d,w,V,r,l,(1+(np.abs(z)>=abs(r)).sum())/(n+1)))
    (da,wa,Va,ra,la,pa),(db,wb,Vb,rb,lb,pb)=o; na,nb=nz(len(da),len(ctrl)),nz(len(db),len(ctrl)); df=np.arctanh(rb)-np.arctanh(ra); pd_=np.nan
    if n: c=np.tanh((na*np.arctanh(ra)+nb*np.arctanh(rb))/(na+nb)); s=np.arctanh(sims(db,'bone',b,ctrl,wb,Vb,c,n))-np.arctanh(sims(da,'bone',b,ctrl,wa,Va,c,n)); pd_=(1+(np.abs(s-s.mean())>=abs(df-s.mean())).sum())/(n+1)
    q=dict(test=nm,voice=b,n_phyllo=len(da),r_phyllo=ra,p_phyllo=pa,n_insect=len(db),r_insect=rb,p_insect=pb,diff_z=df,p_diff=pd_,lam=f'{la:.2f}/{lb:.2f}')
    if show: R.append(q)
    return q
m=both('MAIN mass held','low'); both('mass held','narrow'); both('mass held','long')
for v in('low','narrow','long'): both('mass not held',v,())
AER=I[I.how=='aerial']; both('aerial hunters only','low',B=AER); both('aerial hunters only','narrow',B=AER); FRU=P[P.how=='fruit']; ANI=P[P.how=='animal_glean']; both('fruit-eating Phyllostomidae','low',A=FRU)
lo,hi=P.low.min(),P.low.max(); NAR=I[I.low.between(lo,hi)]; both('insect-eaters inside the phyllostomid frequency range','low',B=NAR); V_=I[I.fam=='Vespertilionidae']; both('Vespertilionidae only','low',B=V_); both('Vespertilionidae only','narrow',B=V_); O_=I[I.fam!='Vespertilionidae']; both('insect-eaters without Vespertilionidae','low',B=O_)
Q=pd.DataFrame(R); pd.set_option('display.width',240); Q.to_csv('results/coupling.csv',index=False); print(Q.round(3).to_string()); h=sorted([(m['p_phyllo'],'phyllostomid coupling'),(m['p_insect'],'insect-eater coupling'),(m['p_diff'],'difference')]); c=0; print('Holm:',[(n,round(c:=min(1,max(c,p*(3-i))),4)) for i,(p,n) in enumerate(h)])
ge=lambda d:d.index.str.split('_').str[0]
for nm,d,A_ in(('phyllostomid',P,True),('insect-eaters',I,False)):
    z=[(lambda q:(q['r_phyllo'] if A_ else q['r_insect'],u))(both('','low',n=0,show=False,**({'A':d[ge(d)!=u]} if A_ else {'B':d[ge(d)!=u]}))) for u in sorted(set(ge(d.dropna(subset=['low']))))]; print(nm,'leave one genus out r',round(min(z)[0],2),min(z)[1],round(max(z)[0],2),max(z)[1])
print('\nspread and rate'); 
for v in('bone','low','narrow','mass'):
    o=[]
    for d in(P,I): e,w,V=prep(d,[v]); y=V.T@e[v].values; u=V.T@np.ones(len(e)); b=(y*u/w).sum()/(u*u/w).sum(); o.append((len(e),e[v].std(),((y-b*u)**2/w).sum()/(len(e)-1)))
    print(f"{v:7s} sd phyllostomid {o[0][1]:.3f} (n {o[0][0]}) insect-eaters {o[1][1]:.3f} (n {o[1][0]}) | rate ratio insect/phyllostomid {o[1][2]/o[0][2]:.2f}")
print('phyllostomid peak kHz',np.exp(-P.low).describe()[['min','25%','50%','75%','max']].round(0).tolist(),'insect-eaters',np.exp(-I.low).describe()[['min','25%','50%','75%','max']].round(0).tolist())
print('\nheight, insect-eaters by nets and sight'); X=pd.read_csv('../voice_open_v1/results/no_recorder_rows.csv').drop(columns=['mass'],errors='ignore'); z=lambda s:(s-s.mean())/s.std(); T=I.dropna(subset=['bone','low']).copy(); T['zb'],T['zl']=z(T.bone),z(T.low); T['shared']=T.zb+T.zl; T['apart']=T.zb-T.zl; X=X[['region','key','y','family']].merge(T[['zb','zl','shared','apart']],left_on='key',right_index=True); print('species',X.key.nunique())
for nm,v,c in(('shared part','shared',['apart']),('difference','apart',['shared']),('bone, voice held','zb',['zl']),('voice, bone held','zl',['zb']),('bone','zb',None),('voice','zl',None),('shared part alone','shared',None)):
    try: r=pool(X,v,ctrl=c,minn=3); print(f"  {nm:20s} rho {r['rho']:+.2f} P {r['p_shuffle']:.3f}/{r['p_tree']:.3f} regions {r['k']} species {r['species']}")
    except Exception as e: print('  ',nm,'not enough',type(e).__name__)
