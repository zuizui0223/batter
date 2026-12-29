"""python3 run.py : see PLAN.md"""
import os,sys; HERE0=os.path.dirname(os.path.abspath(__file__)); T3=os.path.join(HERE0,'../trait_three_niches_v1'); sys.path.insert(0,T3); src=open(os.path.join(T3,'run.py')).read().split("A=table(N,")[0].split('"""python3 run.py : see PLAN.md"""')[1]; exec(src)
RES=os.path.join(HERE0,'results')
S=pd.read_csv('../complete_v1/inputs/surveys.csv'); KY=pd.read_csv('../new_sources_v1/inputs/keys.csv').drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S['key']=S.taxon_key.map(KY).fillna(S.taxon_key); S=S[(S.method=='capture')&(S.landscape_id!='Greensboro')&S.n.notna()&S.q.notna()]; S=S[~S.origin.str.contains('effort unknown',case=False,na=False)&~(S.landscape_id.eq('Madre_Selva')&~S.panel_id.str.contains('pooled',na=False))]
def recs(nmin=0): h=S.assign(k=S.n*S.q).groupby(['landscape_id','key'])[['k','n']].sum().reset_index(); h=h[h.n>=nmin].reset_index(drop=True); h['y']=np.log((h.k+.5)/(h.n-h.k+.5)); h['v']=1/(h.k+.5)+1/(h.n-h.k+.5); return h
def height(h,base):
    fi=pd.factorize(h.landscape_id)[0]; si,sk=pd.factorize(h.key); y,v=h.y.values,h.v.values; q,_=M.fit(y,v,fi,si); W=np.linalg.inv(q[0]*(fi[:,None]==fi)+np.diag(q[2]+v)); Zz=(si[:,None]==np.arange(len(sk))).astype(float); C=np.linalg.pinv(Zz.T@W@Zz); k=np.array(sk,dtype=object); d=base.copy(); d['height']=pd.Series(C@(Zz.T@(W@y)),index=k); d['hw']=pd.Series(1/(np.diag(C)+q[1]),index=k); return d[d.height.notna()]
h=recs()
def tree(d): g_=cm.cov_of(np.array([back.get(k,k) for k in d.index])); return g_/np.diag(g_).mean()
def score(d,ax,cols=None,B=0,extra=None):
    Y,w=prep(d,ax) if extra is None else extra; F=folds(d.genus)
    if cols is None: P=cvphy(Y,F,w,list(d.index)); B0=cvpred(np.zeros((len(d),1)),Y,F,w)[1]; return r2(Y,P,B0,w),np.nan
    X=d[cols].values.astype(float); P,B0=cvpred(X,Y,F,w); o=r2(Y,P,B0,w); p=np.nan
    if B: Lc=np.linalg.cholesky(tree(d)+1e-6*np.eye(len(d))); g=np.random.default_rng(1); z=[r2(Y,cvpred(Lc@g.standard_normal(X.shape),Y,F,w)[0],B0,w) for _ in range(B)]; p=(1+(np.array(z)>=o).sum())/(B+1)
    return o,p
def lam(d,ax):
    Y,w=prep(d,ax); Gm=tree(d); n=len(d); L_=np.linspace(0,.99,34); ll=[]
    for l in L_:
        V=l*Gm+(1-l)*np.diag(w.mean()/w); Wi=np.linalg.inv(V); o=np.ones(n); s=0
        for j in range(Y.shape[1]): m=(o@Wi@Y[:,j])/(o@Wi@o); r=Y[:,j]-m; s+=-.5*(np.linalg.slogdet(V)[1]+n*np.log(r@Wi@r/n))
        ll.append(s)
    ll=np.array(ll); i=ll.argmax(); ok=L_[ll>=ll[i]-1.92]; return L_[i],ok.min(),ok.max(),2*(ll[i]-ll[0])
print('== 1. relatives or body'); O=[]
for nm,d in(('finger+voice+mass species',height(h,G)),('all species with diet and range',height(h,D[D[FD+CL].notna().all(axis=1)]))):
    for ax in('food','vertical','climate'):
        l=lam(d,ax); a=score(d,ax); b=score(d,ax,TR,1999) if nm.startswith('finger') else (np.nan,np.nan); O.append(dict(sample=nm,species=len(d),axis=ax,relatives=a[0],body=b[0],P_body=b[1],lam=l[0],lam_lo=l[1],lam_hi=l[2],LR=l[3]))
O=pd.DataFrame(O); print(O.round(3).to_string()); O.to_csv(RES+'/1_relatives_or_body.csv',index=False)
print('== 2. which part of the body'); Q=[]
for nm,cs,b in(('all five measured',['wl','ar','mass','finger','peak'],D[~D.hd]),('without voice',['wl','ar','mass','finger'],D)):
    d=height(h,b[b[cs].notna().all(axis=1)])
    for u in[[x] for x in cs]+[['wl','ar','mass']]+([['wl','ar','mass','finger']]): o,p=score(d,'vertical',u,1999); Q.append(dict(sample=nm,species=len(d),families=d.family.nunique(),trait='+'.join(u),R2=o,P=p))
Q=pd.DataFrame(Q); print(Q.round(3).to_string()); Q.to_csv(RES+'/2_which_trait.csv',index=False)
print('== 3. do neighbours move a species'); g=np.random.default_rng(3)
def setup(nmin=0,guild=False):
    x=recs(nmin); x=x[x.groupby('landscape_id').key.transform('size')>=3].reset_index(drop=True); fl=x.landscape_id.unique(); keys=x.key.unique(); ME={}
    for f in fl:
        o=x[x.landscape_id!=f]; fi=pd.factorize(o.landscape_id)[0]; si,sk=pd.factorize(o.key); q,_=M.fit(o.y.values,o.v.values,fi,si); W=np.linalg.inv(q[0]*(fi[:,None]==fi)+q[1]*(si[:,None]==si)+np.diag(q[2]+o.v.values)); mu=(W@o.y.values).sum()/W.sum(); al=q[1]*((si[:,None]==np.arange(len(sk))).T@(W@(o.y.values-mu))); ME[f]=pd.Series(al,index=np.array(sk,dtype=object))
    q,_=M.fit(x.y.values,x.v.values,pd.factorize(x.landscape_id)[0],pd.factorize(x.key)[0]); bw=.5*np.sqrt(q[1]); gd=pd.Series({k:('fruit' if t.diet_fruit_pct.get(k,0)>=50 else 'invert' if t.diet_invertebrate_pct.get(k,0)>=50 else 'other') for k in keys}); return x,fl,ME,bw,gd,q
def push(x,ME,bw,gd,roster,guild):
    p=np.full(len(x),np.nan)
    for i,(f,k) in enumerate(zip(x.landscape_id.values,x.key.values)):
        m=ME[f]
        if k not in m.index: continue
        r=[j for j in roster[f] if j!=k and j in m.index and (not guild or gd[j]==gd[k])]
        if not r: continue
        e=m[k]-m[r].values; p[i]=(np.exp(-e**2/2/bw**2)*np.sign(e)).sum()/len(r)
    return p
def reg(x,p,y,q):
    ok=np.isfinite(p); 
    while True:
        s=x.key[ok].map(x.key[ok].value_counts())>=2; f=x.landscape_id[ok].map(x.landscape_id[ok].value_counts())>=2; b=(s&f).values
        if b.all(): break
        ii=np.where(ok)[0]; ok=np.zeros(len(x),bool); ok[ii[b]]=True
    d=x[ok]; X=np.column_stack([p[ok],pd.get_dummies(d.key).values.astype(float),pd.get_dummies(d.landscape_id).values.astype(float)[:,1:]]); w=1/(q[2]+d.v.values); s=np.sqrt(w); X_=X*s[:,None]; Z=X_[:,1:]; r=X_[:,0]-Z@np.linalg.lstsq(Z,X_[:,0],rcond=None)[0]; return (r@(y[ok]*s))/(r@r),ok,np.sqrt(r@r)
U=[]
for nm,nmin,guild in(('all neighbours',0,False),('same diet only',0,True),('10+ records',10,False)):
    x,fl,ME,bw,gd,q=setup(nmin,guild); ro={f:set(z.key) for f,z in x.groupby('landscape_id')}; p=push(x,ME,bw,gd,ro,guild); y=x.y.values; b,ok,inf=reg(x,p,y,q); J=[]
    for f in x.landscape_id[ok].unique(): m=(x.landscape_id!=f).values; xx=x[m].reset_index(drop=True); J.append(reg(xx,p[m],y[m],q)[0])
    J=np.array(J); n=len(J); se=np.sqrt((n-1)/n*((J-J.mean())**2).sum()); z=[]
    for _ in range(1999 if nmin==0 and not guild else 499):
        pr=dict(zip(fl,g.permutation(fl))); z.append(reg(x,push(x,ME,bw,gd,{f:ro[pr[f]] for f in fl},guild),y,q)[0])
    z=np.array(z); P=(1+(np.abs(z-z.mean())>=abs(b-z.mean())).sum())/(len(z)+1); sdp=np.nanstd(p[ok]); U.append(dict(sample=nm,rows=int(ok.sum()),species=x.key[ok].nunique(),forests=x.landscape_id[ok].nunique(),coef=b,lo=b-2.09*se,hi=b+2.09*se,P=P,null_mean=z.mean(),null_sd=z.std(),sd_push=sdp,within_sd=1/inf)); print({k:(round(float(v),3) if isinstance(v,(float,np.floating)) else v) for k,v in U[-1].items()},flush=True)
    if nm=='all neighbours':
        # percentage points at the middle of the scale for a change from no neighbours to the strongest usual push
        hi=np.nanquantile(np.abs(p[ok]),.9); pt=lambda c:100*(1/(1+np.exp(-c*hi))-.5); print('strong push (90%)',round(hi,3),'shift in points',round(pt(b),1),[round(pt(U[-1]['lo']),1),round(pt(U[-1]['hi']),1)],'; species variance',q[1].round(2),'species x forest',q[2].round(2),'forest',q[0].round(2)); det=2.8*se; print('detectable with 80% power',round(det,2),'=',round(pt(det),1),'points')
pd.DataFrame(U).to_csv(RES+'/3_neighbours.csv',index=False)
