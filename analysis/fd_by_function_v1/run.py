"""python3 run.py : see PLAN.md"""
import os; HF=os.path.dirname(os.path.abspath(__file__)); TN=os.path.join(HF,'../trait_niche_map_v1'); src=open(os.path.join(TN,'run.py')).read().split("if __name__=='__main__':")[0].replace('os.path.dirname(os.path.abspath(__file__))','TN',1); os.chdir(TN); exec(src); os.chdir(HF)
pos=pd.Series(np.arange(len(c)),index=c.index); keys=np.array(sorted(R)); M_=np.zeros((len(c),len(keys)),np.float32)
for j,k in enumerate(keys): M_[pos[R[k]].values,j]=1
rich=M_.sum(1); part=np.where(c.lon<-30,'Americas',np.where(c.lon<60,'Africa-Europe','Asia-Pacific')); isP=np.array([fam.get(k)=='Pteropodidae' for k in keys]); isC=np.array([fam.get(k) in HD or k in HDS for k in keys])
zs=lambda v:(v-np.nanmean(v))/np.nanstd(v); allv=lambda q:lg(q).reindex(keys).values.astype(float)
VO=np.c_[zs(-allv('peak_frequency_khz')),zs(allv('call_duration_ms'))]; VN=np.where(isC[:,None],np.nan,VO); FI=zs(U.finger.reindex(keys).values.astype(float))[:,None]; MA=zs(U.mass.reindex(keys).values.astype(float))[:,None]
def fd(X,Mx,ok=None):
    ok=np.isfinite(X).all(1) if ok is None else ok; Y=X[ok]; D_=np.sqrt(((Y[:,None]-Y[None])**2).sum(-1)); W=Mx[:,ok]; n=W.sum(1); return np.einsum('ij,ij->i',W@D_,W)/np.maximum(n*(n-1),1),n,ok
def ses(X,ok,v,n,seed=1,B=999):
    g=np.random.default_rng(seed); o=np.full(len(v),np.nan)
    for p in set(part):
        c_=part==p; pool=np.where(ok&(M_[c_].sum(0)>0))[0]; Y=X[pool]; D_=np.sqrt(((Y[:,None]-Y[None])**2).sum(-1)); mu,sd={},{}
        for m in np.unique(n[c_]).astype(int):
            if m<5 or m>len(pool): continue
            z=[]
            for _ in range(B): i=g.permutation(len(pool))[:m]; z.append(D_[np.ix_(i,i)].sum()/(m*(m-1)))
            mu[m],sd[m]=np.mean(z),np.std(z)
        for i in np.where(c_)[0]:
            m=int(n[i]); o[i]=(v[i]-mu[m])/sd[m] if m in mu and sd[m]>0 else np.nan
    return o
den={'voice':(M_[:,~isP]).sum(1),'voice_no_cf':(M_[:,~isP&~isC]).sum(1),'finger':rich,'mass':rich}; O=c[['row','col','lon','lat','rain','cold','season']].copy(); O['rich']=rich; O['part']=part; keep={}
for nm,X in(('voice',VO),('voice_no_cf',VN),('finger',FI),('mass',MA)):
    v,n,ok=fd(X,M_); m=(n>=5)&(n/np.maximum(den[nm],1)>=.5); keep[nm]=m; O[nm]=np.where(m,v,np.nan); O[nm+'_n']=n; O[nm+'_ses']=np.where(m,ses(X,ok,v,n),np.nan); print(nm,'species',ok.sum(),'cells',m.sum(),{p:(int((m&(part==p)).sum()),round(float(np.nanmedian(O[nm][part==p])),2) if (m&(part==p)).any() else None,round(float(np.nanmedian(O[nm+'_ses'][part==p])),2) if (m&(part==p)).any() else None) for p in('Americas','Africa-Europe','Asia-Pacific')},'(cells, median FD, median SES)',flush=True)
O.to_csv('results/map.csv.gz',index=True); sp=lambda a,b:pd.Series(a).corr(pd.Series(b),method='spearman')
print('\nvoice with and without CF bats: map rho %.2f'%sp(O.voice,O.voice_no_cf)); b=keep['voice']&keep['finger']; print('cells with both',b.sum()); 
g=np.random.default_rng(5); Km=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in keys],dtype=object))+1e-6*np.eye(len(keys))); okV,okF=np.isfinite(VO).all(1),np.isfinite(FI).all(1)
for area,q in(('all',b),('Americas',b&(part=='Americas')),('Europe',b&(part=='Africa-Europe')&(c.lat>35).values),('Americas, tropics',b&(part=='Americas')&(c.lat.abs()<23.5).values)):
    if q.sum()<50: continue
    ob=sp(O.voice.values[q],O.finger.values[q]); z=[]
    for _ in range(499): A_=Km@g.standard_normal((len(keys),3)); z.append(sp(fd(A_[:,:2],M_[q],okV)[0],fd(A_[:,2:],M_[q],okF)[0]))
    z=np.array(z); print(area,'cells',q.sum(),'voice FD vs finger FD rho %.2f | traits evolving on the tree: median %.2f [%.2f, %.2f], P(as low) %.3f'%(ob,np.median(z),*np.quantile(z,[.025,.975]),(1+(z<=ob).sum())/500))
for nm,X in(('voice',VO),('finger',FI)):
    ok=np.isfinite(X).all(1); r=[]
    for _ in range(50): o2=ok&(g.random(len(ok))<.5); v,n,_o=fd(X,M_,o2); q=keep[nm]&(n>=3); r.append(sp(v[q],O[nm].values[q]))
    print(nm,'half of the species: map rho median %.2f, lowest %.2f'%(np.median(r),min(r)))
print('\nwith rain (description only):',{(nm,p):round(sp(O[nm].values[part==p],O.rain.values[part==p]),2) for nm in('voice','finger') for p in('Americas','Africa-Europe','Asia-Pacific') if keep[nm][part==p].sum()>200})
