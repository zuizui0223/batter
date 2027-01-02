"""python3 run.py > results/log.txt : do bats shift height or body where similar competitors occur? See PLAN.md"""
import os,io,contextlib,numpy as np,pandas as pd
H=os.path.dirname(os.path.abspath(__file__)); W=os.path.join(H,'../trait_niche_map_v1'); os.chdir(W); g0={'__name__':'x','__file__':W+'/run.py'}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open('run.py').read(),W+'/run.py','exec'),g0)
os.chdir(H); cm,back=g0['cm'],g0['back']; NB=9999; OUT=[]
def resid(M,groups,w):
    """weighted projection off dummy groups (exact, dense)"""
    D=np.concatenate([pd.get_dummies(pd.Series(q)).values.astype(float) for q in groups],1); s=np.sqrt(w)[:,None]; Q,R=np.linalg.qr(D*s); keep=np.abs(np.diag(R))>1e-9
    U,S,_=np.linalg.svd(D*s,full_matrices=False); U=U[:,S>1e-9*S[0]]; A=M*s; return A-U@(U.T@A)
# ---------- T1
d=pd.read_csv('inputs/panels_pr199.csv'); gd=pd.read_csv('inputs/guild_pr200.csv').set_index('accepted_key').foraging_group; d['guild']=d.bat.map(gd); d['panel']=d.forest+'|'+d.method
sp=pd.Index(sorted(d.bat.unique())); X={k:d.groupby('bat')[k].first().reindex(sp).values for k in('ratio','lower_call','mass')}; G=gd.reindex(sp).fillna("none").to_numpy(dtype=object)
L=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sp],dtype=object))+1e-6*np.eye(len(sp)))
def t1(d,x='ratio',other=False,hf=1.,logit=False,nb=NB,label='T1 height, finger ratio',seed=1,jack=True):
    d=d.reset_index(drop=True); si=sp.get_indexer(d.bat); v=X[x]; n=len(d); pn=d.panel.to_numpy(dtype=object); same=(pn[:,None]==pn[None])&(si[:,None]!=si[None]); gg=G[si]; same&=(gg[:,None]!=gg[None]) if other else (gg[:,None]==gg[None]); I,J=np.where(same)
    sd=lambda v:np.sqrt(np.mean([np.var(v[G==q],ddof=1) for q in pd.unique(G) if (G==q).sum()>2])); y=d.upper_share.values.astype(float)
    if logit: y=np.log(np.clip(y,.02,.98)/(1-np.clip(y,.02,.98)))
    w=1/(d.groupby('cluster').panel.transform('nunique')*d.groupby('panel').bat.transform('size')).values.astype(float); w=w/w.sum()
    def force(V):
        """V: draws x species"""
        out=np.zeros((len(V),n))
        for a in range(0,len(V),500):
            B=V[a:a+500]; h=np.array([sd(b) for b in B])*hf; z=B[:,si[I]]-B[:,si[J]]; f=np.sign(z)*np.exp(-np.abs(z)/h[:,None])
            np.add.at(out[a:a+500].T,I,f.T)
        return out
    def beta(Fm,y,w,d):
        R=resid(np.c_[y,Fm.T],[d.bat.values,d.panel.values],w); e=R[:,0]; F=R[:,1:]; s=(F*F).sum(0); return (F.T@e)/np.maximum(s,1e-12),s
    F0=force(v[None]); b,s=beta(F0,y,w,d); sdF=np.sqrt(s[0]); r=np.random.default_rng(seed)
    P=np.array([v.copy() for _ in range(nb)])
    for q in pd.unique(G):
        k=np.where(G==q)[0]; P[:,k]=v[k][np.argsort(r.random((nb,len(k))),1)]
    bs,_=beta(force(P),y,w,d); Z=r.standard_normal((nb,len(sp)))@L.T; bt,_=beta(force(Z),y,w,d)
    p=lambda z:(1+(np.abs(z)>=abs(b[0])-1e-12).sum())/(nb+1)
    lo=hi=np.nan; jk=[]
    if jack:
        for c in d.cluster.unique(): k=(d.cluster!=c).values; jk.append(beta(F0[:,k],y[k],w[k],d[k])[0][0])
        jk=np.array(jk); m=len(jk); se=np.sqrt((m-1)/m*((jk-jk.mean())**2).sum()); lo,hi=b[0]-2.05*se,b[0]+2.05*se
    rep=d.bat.map(d.groupby('bat').cluster.nunique())>1; row=dict(test=label,beta=b[0],lo=lo,hi=hi,P_shuffle=p(bs),P_tree=p(bt),P=max(p(bs),p(bt)),units=d.cluster.nunique(),species=int(d[rep].bat.nunique()),rows=int(rep.sum()),pairs=len(I)//2,min_delete=np.min(jk) if len(jk) else np.nan,max_delete=np.max(jk) if len(jk) else np.nan); OUT.append(row); return row
t1(d)
t1(d,other=True,label='T1 control: competitors of other guilds')
for x,l in(('lower_call','lower call'),('mass','mass')): t1(d,x=x,label='T1 with '+l)
for h in(.5,2): t1(d,hf=h,label=f'T1 h x{h}')
t1(d,logit=True,label='T1 logit'); t1(d[d.method=='capture'],label='T1 nets'); t1(d[d.method=='acoustic'],label='T1 recorders')
# ---------- T2
T='../../database/tables/'; v=pd.read_csv(T+'trait_values.csv.gz',low_memory=False); v=v[v.source.str.contains('Crane')&v.trait.isin(['mass_g','aspect_ratio'])&(v.value>0)].copy(); v['country']=v.note.astype(str).str.extract(r'study \d+, ([^,]+)')[0].str.strip()
fix={'Jamacia':'Jamaica','Austrailia':'Australia','Swaziland':'Eswatini','Scotland':'United Kingdom','USA':'United States'}; v['country']=v.country.replace(fix); cl=pd.read_csv(T+'country_list.csv.gz'); real=set(cl.country); v=v[v.country.isin(real)]
pres=cl.groupby('country').accepted_key.agg(set); tr=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); fam=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family
print('countries matched',sorted(v.country.unique()))
def t2(trait,col,level='genus',hf=1.,label='',seed=2):
    q=v[v.trait==trait].assign(y=lambda a:np.log(a.value)).groupby(['accepted_key','country']).y.mean().reset_index(); x=np.log(tr[col].dropna()); x=x[np.isfinite(x)]; gen=lambda k:k.split('_')[0]
    lab=(lambda k:gen(k)) if level=='genus' else (lambda k:(fam.get(k),tr.foraging_group.get(k))); gs=pd.Series({k:str(lab(k)) for k in x.index}); h=np.sqrt(x.groupby(pd.Series({k:gen(k) for k in x.index})).var(ddof=1).dropna().mean())*hf
    F=[];nc=[]
    for k,c in zip(q.accepted_key,q.country):
        if k not in x.index: F.append(np.nan); nc.append(0); continue
        o=[j for j in pres[c] if j!=k and j in x.index and gs[j]==gs[k]]; z=x[k]-x[o].values if o else np.array([]); F.append(float((np.sign(z)*np.exp(-np.abs(z)/h)).sum())); nc.append(len(o))
    q['F']=F; q['n']=nc; q=q.dropna()
    while True:
        m=len(q); q=q[(q.groupby('accepted_key').country.transform('size')>1)]; q=q[q.groupby('country').accepted_key.transform('size')>1]
        if len(q)==m: break
    q=q.reset_index(drop=True); w=np.ones(len(q)); q['genus']=q.accepted_key.map(gen)
    def beta(q,ys=None):
        R=resid(np.c_[q.F.values,q.y.values],[q.accepted_key.values,q.country.values],np.ones(len(q))); f=R[:,0]; return (f@R[:,1])/max((f*f).sum(),1e-12),f,R[:,1]
    b,f,e=beta(q); r=np.random.default_rng(seed); idx=[np.where(q.accepted_key==k)[0] for k in q.accepted_key.unique()]; zz=np.empty(NB); ss=(f*f).sum()
    for a in range(NB):
        pe=e.copy()
        for i in idx: pe[i]=e[r.permutation(i)]
        zz[a]=f@pe/ss
    jk=np.array([beta(q[q.genus!=c])[0] for c in q.genus.unique()]); m=len(jk); se=np.sqrt((m-1)/m*((jk-jk.mean())**2).sum())
    row=dict(test=label,beta=b,lo=b-2*se,hi=b+2*se,P=(1+(np.abs(zz)>=abs(b)-1e-15).sum())/(NB+1),units=m,species=q.accepted_key.nunique(),rows=len(q),pairs=int(q.n.sum()),min_delete=jk.min(),max_delete=jk.max(),countries=q.country.nunique()); OUT.append(row); q.to_csv('results/'+label.split()[0]+'_rows.csv',index=False) if level=='genus' and hf==1 else None; return row
t2('mass_g','mass_g',label='T2a body mass'); t2('aspect_ratio','aspect_ratio',label='T2b wing aspect ratio')
for a,b_,l in(('mass_g','mass_g','mass'),('aspect_ratio','aspect_ratio','aspect')):
    t2(a,b_,level='guild',label=f'T2 {l}, same family and guild')
    for h in(.5,2): t2(a,b_,hf=h,label=f'T2 {l}, h x{h}')
R=pd.DataFrame(OUT); M=R[R.test.isin(['T1 height, finger ratio','T2a body mass','T2b wing aspect ratio'])].sort_values('P'); R['holm']=np.nan; R.loc[M.index,'holm']=np.minimum(1,np.maximum.accumulate(M.P.values*np.arange(3,0,-1)))
R.to_csv('results/tests.csv',index=False); print(R.round(4).to_string())
