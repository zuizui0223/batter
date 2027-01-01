"""python3 run.py : see PLAN.md and AMENDMENT.md"""
from data import *; from sklearn.linear_model import LogisticRegression; from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler; from sklearn.pipeline import make_pipeline
OUT={}; lg=lambda p:np.log(p/(1-p)); ex=lambda x:1/(1+np.exp(-x))
# 1 vertical
H['g']=H.key.str.split('_').str[0]; H['bone_']=H.key.map(np.log(t.digit3_over_digit5)); fi=pd.factorize(H.landscape_id)[0]; si,sk=pd.factorize(H.key); y=H.y.to_numpy(float); v=H.v.to_numpy(float)
def gls(X,th):
    a,b,c_=th; V=a*(fi[:,None]==fi)+b*(si[:,None]==si)+np.diag(c_+v); W=np.linalg.inv(V); A=np.linalg.inv(X.T@W@X); return A@X.T@W@y,A
Zs=lambda x:(x-x.mean())/x.std()
th0,_=M.fit(y,v,fi,si); X=np.column_stack([np.ones(len(y)),H.food]); th1,_=M.fit(y,v,fi,si,X); bet,A=gls(X,th1); se=A[1,1]**.5
def tstat(f,th): b,A=gls(np.column_stack([np.ones(len(y)),f[si]]),th); return b[1]/A[1,1]**.5
fs=fd.food[sk].values; o=tstat(fs,th0); sh,bm=nulls(fs,list(sk),999); p=[P2(o,np.array([tstat(z,th0) for z in q])) for q in(sh,bm)]
print(f'1 vertical: {len(H)} rows, {len(sk)} species, {H.landscape_id.nunique()} forests; log-odds per +.1 tree share {bet[1]/10:.3f} [{(bet[1]-1.96*se)/10:.3f},{(bet[1]+1.96*se)/10:.3f}]; P shuffle {p[0]:.4f} tree {p[1]:.4f}; species variance {th0[1]:.2f} -> {th1[1]:.2f}')
print('   upper share at food .1/.5/.9:',ex(bet[0]+bet[1]*np.array([.1,.5,.9])).round(2)); OUT.update(b0=bet[0],b1=bet[1])
def cv(d,cols,known=False):
    d=d.reset_index(drop=True); pr=np.zeros(len(d)); f_,k_=d.landscape_id.values,d.key.values
    for (f,g),i in d.groupby(['landscape_id','g']).groups.items():
        r=d[(d.landscape_id!=f)&((d.g!=g)|known)]; X=np.column_stack([np.ones(len(r))]+[r[c] for c in cols]); fi_,si_=pd.factorize(r.landscape_id)[0],pd.factorize(r.key)[0]; q,_=M.fit(r.y.values,r.v.values,fi_,si_,X); V=q[0]*(fi_[:,None]==fi_)+q[1]*(si_[:,None]==si_)+np.diag(q[2]+r.v.values); W=np.linalg.inv(V); be=np.linalg.solve(X.T@W@X,X.T@W@r.y.values); pr[i]=np.column_stack([np.ones(len(i))]+[d.loc[i,c] for c in cols])@be
    return pr
def score(d,pr):
    assert np.isfinite(pr).all(); d=d.reset_index(drop=True).assign(p=pr); r=[]
    for f,h in d.groupby('landscape_id'):
        if len(h)<3: continue
        w=1/(h.v+.5); yy=h.y-np.average(h.y,weights=w); pp=h.p-np.average(h.p,weights=w); r.append((f,len(h),np.average(yy**2,weights=w),np.average((yy-pp)**2,weights=w),spearmanr(h.y,h.p)[0]))
    return pd.DataFrame(r,columns='forest n e0 e rho'.split()).set_index('forest')
from scipy.stats import spearmanr
H['mass_']=H.mass; rows=[]
for nm,d,sets in(('all species',H.dropna(subset=['mass_']),[['food'],['mass_']]),('species with finger bones',H.dropna(subset=['bone_','mass_']),[['food'],['bone_'],['mass_'],['food','bone_']])):
    for cols in sets: s_=score(d,cv(d,cols)); rows.append(dict(sample=nm,predictor='+'.join(cols),species=d.key.nunique(),forests=len(s_),better=int((s_.e<s_.e0).sum()),error_removed=1-s_.e.sum()/s_.e0.sum(),median_rho=s_.rho.median(),rho_positive=int((s_.rho>0).sum()))); s_.to_csv(f'results/cv_{nm.split()[0]}_{"_".join(cols)}.csv')
s_=score(HH:=H.dropna(subset=['mass_']),cv(HH,['food'],True)); rows.append(dict(sample='all species, only the forest left out (added after the result)',predictor='food',species=HH.key.nunique(),forests=len(s_),better=int((s_.e<s_.e0).sum()),error_removed=1-s_.e.sum()/s_.e0.sum(),median_rho=s_.rho.median(),rho_positive=int((s_.rho>0).sum())))
r=pd.DataFrame(rows); r.to_csv('results/vertical_cv.csv',index=False); print(r.round(2).to_string())
# 2 horizontal
E=c[['temp','range_t']].assign(rain=np.sqrt(c.rain),dry=np.sqrt(c.dry)); E=np.column_stack([E,E**2]); bl=pd.factorize(((c.lat//10)*1000+c.lon//10).to_numpy())[0]; g=np.random.default_rng(1); fold=g.permutation(bl.max()+1)[bl]%5; mk=lambda:make_pipeline(StandardScaler(),LogisticRegression(C=1,max_iter=2000)); hz=[]; SU=np.zeros(Z.shape)
for j,k in enumerate(sp):
    q=np.full(len(c),np.nan); a_u=[]
    for f in range(5):
        tr,te=fold!=f,fold==f
        if Z[tr,j].sum()<5: continue
        q[te]=mk().fit(E[tr],Z[tr,j]).predict_proba(E[te])[:,1]
    ok=np.isfinite(q); SU[:,j]=mk().fit(E,Z[:,j]).predict_proba(E)[:,1]; hz.append((k,int(Z[:,j].sum()),roc_auc_score(Z[ok,j],q[ok])))
hz=pd.DataFrame(hz,columns=['key','cells','auc']); hz.to_csv('results/horizontal_auc.csv',index=False); print('2 horizontal: AUC median',hz.auc.median().round(2),'range',hz.auc.min().round(2),hz.auc.max().round(2),'>.8 in',(hz.auc>.8).sum(),'of',len(hz))
# main questions
ct=np.array([[c.temp.values[Z[:,j]].mean(),np.log(c.rain.values[Z[:,j]]+1).mean()] for j in range(len(sp))]); sh,bm=nulls(food,list(sp),9999)
def r2(F,C_): Xc=np.column_stack([np.ones(len(C_)),Zs(C_)]); Q=np.linalg.qr(Xc)[0]; F=F-F.mean(-1,keepdims=True); return ((F@Q)**2).sum(-1)/(F**2).sum(-1)
def qa(F,j): return r2(F,ct[j])
n_=Z.sum(1); keep=n_>=3; Zk=Z[keep].astype(float); rt=rankdata(c.temp.values[keep]); rp=rankdata(c.rain.values[keep])
def cor(a,b): a=a-a.mean(0); b=b-b.mean(); return (a*b[:,None]).sum(0)/np.sqrt((a**2).sum(0)*(b**2).sum())
def qb(F,j,rk):
    zz=Zk[:,j]; m=zz.sum(1); k_=m>=3; o=[]
    for i in range(0,len(F),500): a=(zz[k_]@F[i:i+500].T)/m[k_,None]; o.append(cor(rankdata(a,axis=0),rankdata(rk[k_])))
    return np.concatenate(o)
ov=(Zk.T@Zk); sz=np.array([Z[:,j].sum() for j in range(len(sp))]); full=Z.astype(float).T@Z.astype(float); W=full/np.minimum.outer(sz,sz); iu=np.triu_indices(len(sp),1)
up=lambda F:ex(bet[0]+bet[1]*F)
def qc(F,j):
    a,b=np.triu_indices(len(j),1); w=W[np.ix_(j,j)][a,b]; U=up(F); d=1-np.abs(U[:,a]-U[:,b]); return (d*w).sum(1)/w.sum()
def one(nm,f,j,two=True):
    F0=food[j][None]; s1,b1=(sh,bm) if len(j)==len(sp) else nulls(food[j],list(sp[j]),9999); o=float(f(F0,j)[0]); a,b=f(s1,j),f(b1,j); q=(lambda z:P2(o,z)) if two else (lambda z:(1+(z>=o-1e-12).sum())/(len(z)+1)); r=dict(test=nm,species=len(j),value=o,null_shuffle=a.mean(),lo_shuffle=np.quantile(a,.025),hi_shuffle=np.quantile(a,.975),lo_tree=np.quantile(b,.025),hi_tree=np.quantile(b,.975),q95=np.quantile(b,.95),p_shuffle=q(a),p_tree=q(b)); r['p']=max(r['p_shuffle'],r['p_tree']); return r
J=np.arange(len(sp)); J10=np.where(fd.tree_fruit_records[sp].values>=10)[0]
T_=[one('a climate niche -> tree fruit (R2)',qa,J,False),one('b temperature vs community height',lambda F,j:qb(F,j,rt),J),one('c overlap in height, weighted by range overlap',qc,J)]
p=np.array([q['p'] for q in T_]); od=np.argsort(p); h=np.zeros(3); m=0
for i,j in enumerate(od): m=max(m,min(1,p[j]*(3-i))); h[j]=m
for q,x in zip(T_,h): q['holm']=x
T_+=[one('a, 10+ records',qa,J10,False),one('b, 10+ records',lambda F,j:qb(F,j,rt),J10),one('b with rainfall',lambda F,j:qb(F,j,rp),J),one('c, 10+ records',qc,J10)]
T_=pd.DataFrame(T_); T_.to_csv('results/questions.csv',index=False); print(T_.round(3).to_string())
# b in real surveys
st=pd.read_csv('../temperature_v1/inputs/site_temperature.csv').set_index('landscape_id')['T']; x=[]
for f,h in H.groupby('landscape_id'):
    if f in st.index and len(h)>=3: x.append((f,st[f],len(h),h.food.mean(),np.average(h.food,weights=h.n),(h.k.sum()/h.n.sum())))
x=pd.DataFrame(x,columns='forest T species food food_w upper'.split()); x.to_csv('results/surveys_temperature.csv',index=False); print('b in surveys: forests',len(x),*[(n,round(spearmanr(x['T'],x[n])[0],2),round(spearmanr(x['T'],x[n])[1],3)) for n in('food','food_w','upper')])
c.assign(n=n_,up=np.where(n_>0,(Z@up(food))/np.maximum(n_,1),np.nan),rich_up=Z@up(food),rich_lo=Z@(1-up(food)),food=np.where(n_>0,Z@food/np.maximum(n_,1),np.nan)).round(4)[['row','col','lat','lon','temp','rain','dry','range_t','n','food','up','rich_up','rich_lo']].to_csv('results/cells.csv.gz')
pd.DataFrame(dict(key=sp,food=food,records=fd.tree_fruit_records[sp].values,upper=up(food),temp=ct[:,0],rain=np.exp(ct[:,1]),cells=sz,surveyed=np.isin(sp,H.key.unique()))).round(3).to_csv('results/species.csv',index=False); np.savez_compressed('results/suitability.npz',suit=SU.astype('f4'),key=sp.astype(str),id=c.index.values)
