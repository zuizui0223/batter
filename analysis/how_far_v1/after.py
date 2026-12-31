"""python3 after.py : follow-ups decided after seeing how_far.csv"""
src=open('run.py').read().split("if __name__=='__main__':")[0]; exec(src)
print('1. what traits add to knowing the relatives (genus hidden)'); out=[]
for ax in AX:
    if ax in('beetles','moths','food_height'): continue
    d=U[SIX].join(N_[ax].rename('y')).dropna(); ks=d.index.values; y=nsc(d.y.values.astype(float)); y=(y-y.mean())/y.std(); X=st(d[SIX].values.astype(float)); KC=treeC(ks); g_={'genus':genus(ks)}; f=lambda Xn,use:fitcv(y,Xn@Xn.T/6,KC,g_,use)[2]['genus'][0]; r0=f(X,'c'); r1=f(X,'tc'); g=np.random.default_rng(7); L_=np.linalg.cholesky(KC+1e-6*np.eye(len(ks))); C2=np.linalg.cholesky(np.corrcoef(X.T)+1e-9*np.eye(6)); z=[[f(st(X[g.permutation(len(ks))]),'tc')-r0 for _ in range(199)],[f(st(L_@g.standard_normal(X.shape)@C2.T),'tc')-r0 for _ in range(199)]]
    p=[(1+(np.array(q)>=r1-r0).sum())/200 for q in z]; out.append(dict(axis=ax,n=len(ks),relatives=r0,both=r1,added=r1-r0,P_shuffle=p[0],P_tree=p[1])); print({k:(round(float(v),3) if not isinstance(v,(str,int)) else v) for k,v in out[-1].items()},flush=True)
pd.DataFrame(out).to_csv('results/added.csv',index=False)
print('\n2. inside a family: family mean known, one trait, genus hidden')
def within(ax,tr,B=1999,only=None):
    d=pd.concat([U[tr],N_[ax],U.family],axis=1).dropna(); d.columns=['x','y','f']; d=d if only is None else d[d.index.isin(only)]; d=d[d.groupby('f').x.transform('size')>=8]; d['g']=genus(d.index.values); d['y']=nsc(d.y.values.astype(float)); fi=pd.factorize(d.f)[0]; gi=pd.factorize(d.g)[0]; y=d.y.values; F=np.eye(fi.max()+1)[fi]
    def r2(x):
        A=np.c_[F,(x-x.mean())/x.std()]; H=np.linalg.pinv(A.T@A); H0=np.linalg.pinv(F.T@F); e,e0=np.zeros(len(y)),np.zeros(len(y)); r,r_=y-A@(H@(A.T@y)),y-F@(H0@(F.T@y))
        for u in range(gi.max()+1): i=np.where(gi==u)[0]; e[i]=np.linalg.lstsq(np.eye(len(i))-A[i]@H@A[i].T,r[i],rcond=None)[0]; e0[i]=np.linalg.lstsq(np.eye(len(i))-F[i]@H0@F[i].T,r_[i],rcond=None)[0]
        return 1-(e@e)/(e0@e0)
    x=d.x.values.astype(float); o=r2(x); g=np.random.default_rng(9); K=np.linalg.cholesky(treeC(d.index.values)+1e-6*np.eye(len(y))); zz=[r2(K@g.standard_normal(len(y))) for _ in range(B)]; zs_=[r2(x[g.permutation(len(x))]) for _ in range(B)]; return len(y),d.f.nunique(),round(o,3),round((1+(np.array(zs_)>=o).sum())/(B+1),4),round((1+(np.array(zz)>=o).sum())/(B+1),4)
print('   (species, families, R2 beyond the family mean, P shuffle, P tree)')
for ax,tr in(('food_height','finger'),('in_forest','finger'),('in_forest','voice_low'),('rain','voice_low'),('rain','finger'),('few_trees','voice_low'),('cold_winter','voice_low'),('season','voice_low'),('flies','mass'),('plant_share','finger')): print('  ',tr,'->',ax,within(ax,tr))
tb=pd.read_csv('../../database/tables/trait_basis.csv.gz'); print('\n3. basis of the call values',list(tb.columns)); q=tb[tb.apply(lambda r:'peak_frequency' in str(r.values),axis=1)]; bc=[c_ for c_ in tb.columns if 'basis' in c_.lower()][0]; print(q[bc].value_counts().head(8).to_string()); ms=set(q[q[bc].astype(str).str.contains('measured|record|sources',case=False)&~q[bc].astype(str).str.contains('imput|phylo|infer',case=False)].accepted_key); print('species with measured peak frequency',len(ms)); print('   rain, calls, measured only',within('rain','voice_low',999,ms))
print('\n4. food-plant height, 62 species: relatives, and relatives + finger ratio (finger centred on the family mean)')
d=pd.concat([U.finger,N_.food_height,U.family],axis=1).dropna(); d.columns=['x','y','f']; ks=d.index.values; y=nsc(d.y.values); y=(y-y.mean())/y.std(); cx=lambda x:st((x-pd.Series(x).groupby(d.f.values).transform('mean').values)[:,None]); KC=treeC(ks); g_={'genus':genus(ks)}; f=lambda X,use:fitcv(y,X@X.T,KC,g_,use)[2]['genus'][0]; r0,r1=f(cx(d.x.values),'c'),f(cx(d.x.values),'tc'); g=np.random.default_rng(3); L_=np.linalg.cholesky(KC+1e-6*np.eye(len(ks))); z=[[f(cx(d.x.values[g.permutation(len(ks))]),'tc')-r0 for _ in range(199)],[f(cx(L_@g.standard_normal(len(ks))),'tc')-r0 for _ in range(199)]]; print('   relatives %.3f both %.3f added %.3f P shuffle %.3f tree %.3f'%(r0,r1,r1-r0,*[(1+(np.array(q)>=r1-r0).sum())/200 for q in z])); out.append(dict(axis='food_height',n=len(ks),relatives=r0,both=r1,added=r1-r0,P_shuffle=(1+(np.array(z[0])>=r1-r0).sum())/200,P_tree=(1+(np.array(z[1])>=r1-r0).sum())/200)); pd.DataFrame(out).to_csv('results/added.csv',index=False)
print('\n5. every trait against every niche, inside families, genus hidden'); W=[]
for ax in('rain','few_trees','season','cold_winter','plant_share','flies','beetles','moths','food_height','in_forest'):
    for tr in SIX:
        try: n,k,r,p1,p2=within(ax,tr,999); W.append(dict(axis=ax,trait=tr,species=n,families=k,R2=float(r),P=max(float(p1),float(p2))))
        except (ValueError,IndexError): pass
W=pd.DataFrame(W); W.to_csv('results/within_family.csv',index=False); print(W.pivot(index='axis',columns='trait',values='R2')[SIX].round(2).to_string()); print(W.pivot(index='axis',columns='trait',values='P')[SIX].round(3).to_string()); print(W.pivot(index='axis',columns='trait',values='species')[SIX].to_string())
