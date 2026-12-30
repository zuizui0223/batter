"""python3 influence.py : how much one species shapes the maps (added after seeing the map)"""
import io,contextlib; src=open('run.py').read().split("PH={'Phyllostomidae'}; A=run(")[0]; exec(src)
h=table(KN,{'Phyllostomidae'}); pos_,var=position(h); ci=pd.Series(np.arange(len(NEO)),index=NEO); tot=np.zeros(len(NEO)); sp=lambda a,b:pd.Series(a).corr(pd.Series(b),method='spearman')
for k in [k for k in R if fam.get(k)=='Phyllostomidae']: tot[ci.reindex(R[k]).dropna().astype(int).values]+=1
for tr in TRT:
    ks=np.array([k for k in pos_.index if k in TV.index and np.isfinite(TV.loc[k,TRT[tr]].values.astype(float)).all()]); X=np.zeros((len(NEO),len(ks)),np.float32)
    for j,k in enumerate(ks): X[ci.reindex(R[k]).dropna().astype(int).values,j]=1
    n=X.sum(1); m=(n>=8)&(n>=.5*tot); X=X[m]; D_=dm(ks,tr); p=pos_[ks].values; U0,L0=rao(X*p,D_),rao(X*(1-p),D_); o=[]
    for j in range(len(ks)): i=np.arange(len(ks))!=j; a,b=rao(X[:,i]*p[i],D_[np.ix_(i,i)]),rao(X[:,i]*(1-p[i]),D_[np.ix_(i,i)]); o.append((ks[j],fam.get(ks[j]),round(float(p[j]),2),int(X[:,j].sum()),round(sp(a,U0),2),round(sp(b,L0),2),round(float((b-a).mean()),3),round(float((b>a).mean()),2)))
    o=pd.DataFrame(o,columns=['species','family','upper_share','cells','rho_upper','rho_lower','diff','lower_higher']); print('\n',tr,'diff all %.3f'%(L0-U0).mean()); print(o.sort_values('rho_upper').head(4).to_string()); print('  layer difference when one species is left out: %.3f to %.3f'%(o['diff'].min(),o['diff'].max())); print(o.sort_values('diff').iloc[[0,1,-2,-1]].to_string()); o.to_csv(f'results/influence_{tr}.csv',index=False)
    k=o.sort_values('rho_upper').species.iloc[0]; print('  values of',k,TV.loc[k].round(2).to_dict(),'| family mean',TV.loc[ks].mean().round(2).to_dict(),'sd',TV.loc[ks].std().round(2).to_dict(),'| raw kHz, ms',float(t.peak_frequency_khz[k]),float(t.call_duration_ms[k]))
