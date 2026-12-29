"""python3 run.py : see PLAN.md"""
import os; HERE1=os.path.dirname(os.path.abspath(__file__)); src=open(os.path.join(HERE1,'../not_obvious_v1/run.py')).read().split("print('== 1.")[0].replace("os.path.dirname(os.path.abspath(__file__))","os.path.join(HERE1,'../not_obvious_v1')",1); exec(src); RES=os.path.join(HERE1,'results')
A_=pd.read_csv('../complete_v1/inputs/surveys.csv'); A_['key']=A_.taxon_key.map(KY).fillna(A_.taxon_key); A_=A_[(A_.method=='acoustic')&A_.n.notna()&A_.q.notna()&~A_.origin.str.contains('effort unknown',case=False,na=False)]
def tab(X_): h=X_.assign(k=X_.n*X_.q).groupby(['method','landscape_id','key'])[['k','n']].sum().reset_index(); h['y']=np.log((h.k+.5)/(h.n-h.k+.5)); h['v']=1/(h.k+.5)+1/(h.n-h.k+.5); return h
x=pd.concat([tab(S.assign(method='capture')),tab(A_)],ignore_index=True); x['fid']=x.method+'|'+x.landscape_id
T0=t.copy(); T0['finger']=np.log(T0.digit3_over_digit5); T0['voice']=-np.log(T0.peak_frequency_khz); T0['mass']=np.log(T0.mass_g); T0['family']=fam.reindex(T0.index); T0['mode']=T0.foraging_group
for q in('finger','voice','mass','mode','family'): x[q]=x.key.map(T0[q])
x=x.dropna(subset=['finger','voice','mass','mode']); x=x[~x.family.isin(HD)&~x.key.isin(HDS)&(x['mode']!='flutter')]; x['echo']=x['mode'].isin(['aerial','trawl']).astype(float)
def fit2(d,B=999,verbose=None,ci=True,cols=('finger','voice','mass')):
    d=d[d.groupby('fid').key.transform('size')>=2].reset_index(drop=True); sp=d.drop_duplicates('key').set_index('key'); Z_={q:(d[q]-sp[q].mean())/sp[q].std() for q in cols}; e=d.echo.values; fi=pd.factorize(d.fid)[0]; si,sk=pd.factorize(d.key); FE=(fi[:,None]==np.arange(fi.max()+1)).astype(float); y,v=d.y.values,d.v.values
    def des(Z): return np.column_stack([FE,e]+[Z[q]*g_ for q in cols for g_ in(e,1-e)])
    X=des({q:Z_[q].values for q in cols}); nf=FE.shape[1]+1
    if np.linalg.matrix_rank(X)<X.shape[1]: X=np.delete(X,FE.shape[1],1); nf-=1; drop=True
    else: drop=False
    th=M.fit(y,v,fi,si,X)[0]; V=th[1]*(si[:,None]==si)+np.diag(th[2]+v)+1e-9*np.eye(len(y)); W=np.linalg.inv(V)
    def est(X,W=W,y=y): C=np.linalg.pinv(X.T@W@X); b=C@(X.T@W@y); return b[nf:],C[nf:,nf:]
    b,C=est(X); L_=[('voice: echo - other',2,3,1),('finger: other - echo',1,0,1)]; val=lambda b:np.array([b[i]-b[j] for _,i,j,_s in L_]); se=np.array([np.sqrt(C[i,i]+C[j,j]-2*C[i,j]) for _,i,j,_s in L_]); sb=np.sqrt(np.diag(C))
    if ci:
        for u in(fi,si):
            J=[]; 
            for k in range(u.max()+1):
                m=u!=k; Xm=X[m]; Wm=np.linalg.inv(V[np.ix_(m,m)]); bb,_=est(Xm,Wm,y[m]); J.append(np.r_[val(bb),bb])
            J=np.array(J); n=len(J); s=np.sqrt((n-1)/n*((J-J.mean(0))**2).sum(0)); se=np.maximum(se,s[:2]); sb=np.maximum(sb,s[2:])
    P=[np.nan]*2; Pb=np.full(len(b),np.nan)
    if B:
        Lc=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sk]))+1e-6*np.eye(len(sk))); g=np.random.default_rng(1); z=[]
        for _ in range(B):
            n=Lc@g.standard_normal((len(sk),2)); n=(n-n.mean(0))/n.std(0); Zn=dict(zip(cols,[n[si,0],n[si,1]]+[Z_[q].values for q in cols[2:]])); Xn=des(Zn); Xn=np.delete(Xn,FE.shape[1],1) if drop else Xn; bn,_=est(Xn); z.append(np.r_[val(bn),bn])
        z=np.array(z); P=[(1+(np.abs(z[:,i]-z[:,i].mean())>=abs(val(b)[i]-z[:,i].mean())).sum())/(B+1) for i in range(2)]; Pb=np.array([(1+(np.abs(z[:,2+i]-z[:,2+i].mean())>=abs(b[i]-z[:,2+i].mean())).sum())/(B+1) for i in range(len(b))])
    r=dict(sample=verbose,rows=len(d),forests=d.fid.nunique(),sp_echo=int(sp.echo.sum()),sp_other=int((1-sp.echo).sum()))
    for i,(q,g_) in enumerate((q,g_) for q in cols for g_ in('echo','other')): r[f'{q}_{g_}']=b[i]; r[f'{q}_{g_}_se']=sb[i]; r[f'{q}_{g_}_P']=Pb[i]
    for i,(nm,*_) in enumerate(L_): r[nm]=val(b)[i]; r[nm+' lo']=val(b)[i]-2*se[i]; r[nm+' hi']=val(b)[i]+2*se[i]; r[nm+' P']=P[i]
    return r
def show(r): print(f"{r['sample']:42s} rows {r['rows']} units {r['forests']} species echo {r['sp_echo']} other {r['sp_other']}\n    voice echo {r['voice_echo']:+.2f} (P {r['voice_echo_P']:.3f}) other {r['voice_other']:+.2f} (P {r['voice_other_P']:.3f}) | finger echo {r['finger_echo']:+.2f} (P {r['finger_echo_P']:.3f}) other {r['finger_other']:+.2f} (P {r['finger_other_P']:.3f})\n    diff voice {r['voice: echo - other']:+.2f} [{r['voice: echo - other lo']:+.2f},{r['voice: echo - other hi']:+.2f}] P {r['voice: echo - other P']:.3f} | diff finger {r['finger: other - echo']:+.2f} [{r['finger: other - echo lo']:+.2f},{r['finger: other - echo hi']:+.2f}] P {r['finger: other - echo P']:.3f}",flush=True)
O=[]
for nm,d in(('MAIN captures and recordings',x),('captures only',x[x.method=='capture']),('recordings only',x[x.method=='acoustic']),('10+ records',x[x.n>=10]),('without gleaners',x[x['mode']!='animal_glean']),('other = not leaf-nosed',x[(x.echo==1)|(x.family!='Phyllostomidae')]),('without BDFFP',x[x.landscape_id!='BDFFP'])):
    try: r=fit2(d,999,nm); O.append(r); show(r)
    except Exception as err: print(nm,'not estimable',repr(err)[:120])
O=pd.DataFrame(O); O.to_csv(RES+'/roles.csv',index=False); p=O.loc[0,['voice: echo - other P','finger: other - echo P']].astype(float).values; i=p.argsort(); hp=np.zeros(2); hp[i[0]]=min(1,2*p[i[0]]); hp[i[1]]=max(hp[i[0]],p[i[1]]); print('Holm: voice %.3f finger %.3f'%tuple(hp))
print(x.drop_duplicates('key').groupby(['mode','family']).size().to_string())
d=height(h,G); Y,w=prep(d,'vertical'); F=folds(d.genus); B0=cvpred(np.zeros((len(d),1)),Y,F,w)[1]; print('height in held genera: relatives %.3f body %.3f both %.3f finger+relatives %.3f'%(r2(Y,cvphy(Y,F,w,list(d.index)),B0,w),r2(Y,cvpred(d[TR].values,Y,F,w)[0],B0,w),r2(Y,cvphy(Y,F,w,list(d.index),d[TR].values),B0,w),r2(Y,cvphy(Y,F,w,list(d.index),d[['finger']].values),B0,w)))
