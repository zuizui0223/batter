from prepare import out,sys,pd,np,Path
from run import expected,rate
from scipy.stats import norm,rankdata
from scipy.special import expit
from itertools import combinations
from collections import defaultdict

tmp=Path(sys.argv[1])
rng=np.random.default_rng(391217)
def diagnostics(v):
    z=v.reshape(8,-1)
    n=z.shape[1]
    def score(a):
        y=norm.ppf((rankdata(a)-.375)/(a.size+.25)).reshape(a.shape)
        w=y.var(1,ddof=1).mean()
        total=(1-1/n)*w+y.mean(1).var(ddof=1)
        ac=np.fft.irfft(abs(np.fft.rfft(y-y.mean(1,keepdims=True),2*n))**2)[:,:n].mean(0)/n
        rho=1-(w-ac)/total
        rho[0]=1
        pairs=np.minimum.accumulate(rho.reshape(-1,2).sum(1))
        return np.sqrt(total/w),a.size/max(1,2*pairs[pairs>0].sum()-1)
    r,e=score(z)
    return max(r,score(abs(z-np.median(z)))[0]),e
def quant(y):return np.quantile(y,[.025,.5,.975])
diag=[];results=[];pp=[]
D=pd.read_csv(out/'main.csv')
def predict(df,mode):
    draws=df.iloc[rng.choice(len(df),4000,replace=False)]
    mu=draws[['mu'+str(i) for i in D.i]].values
    b=draws[['b'+str(j) for j in D.j]].values
    sd=np.exp(draws.alpha.values[:,None]+draws.beta.values[:,None]*D.x.values)
    latent=mu+b+sd*rng.normal(size=(len(draws),D.cell.nunique()))[:,D.cell]
    n=D.count_total.values.astype(int);r=D.effort_ratio.values
    u=np.vstack([D.upper_count.values.astype(int),rng.binomial(n,expit(latent+np.log(r)))])
    y=rate(u,n,r)
    excess=[]
    for _,idx in D.groupby('i').groups.items():
        groups=defaultdict(list)
        for a,c in combinations(idx,2):
            if D.j[a]==D.j[c]:continue
            s=u[:,a]+u[:,c]
            vals,ix=np.unique(s,return_inverse=True)
            noise=np.array([expected(float(n[a]),float(n[c]),float(k),r[a],r[c]) for k in vals])
            groups[D.j[a],D.j[c]].append(abs(y[:,a]-y[:,c])-noise[ix])
        excess.append(np.mean([np.mean(v,axis=0) for v in groups.values()],axis=0))
    E=np.array(excess).T
    species=D.drop_duplicates('i')
    old=pd.read_csv(out.parent/'v38/species.csv').query("method=='capture' and cut==5 and omit=='none' and WL==WL").set_index('species')
    assert len(old)==19 and np.allclose(E[0],old.loc[species.taxon_key].excess,atol=1e-7,rtol=0)
    corr=(E@species.x.values)/((len(species)-1)*E.std(1,ddof=1))
    pp.append([mode,len(draws),corr[0],*quant(corr[1:]),np.mean(corr[1:]<=corr[0]),E[0].mean(),*quant(E[1:].mean(1))])
for mode in ['main','edge','ten','omit','wide','null','low2','bb','noM','noS']:
    f=pd.read_csv(tmp/(mode+'.csv'))
    assert np.isfinite(f.values).all() and np.array_equal(f.chain,np.repeat(range(4),3000))
    for k in f.columns[2:]:
        if f[k].std()>0:diag.append([mode,k,*quant(f[k]),*diagnostics(f[k].values)])
    results.append([mode,*quant(np.exp(f.beta)),(f.beta<0).mean(),*quant(f.mean_wl)])
    if mode in ['null','main']:predict(f,mode)
for name,rows,cols in [('diagnostics',diag,'mode parameter q025 median q975 Rhat bulkESS'),('results',results,'mode SD025 SDmedian SD975 Pr_beta_negative mean025 mean_median mean975'),('predictive',pp,'mode draws observed_r r025 rmedian r975 lower_fraction observed_excess excess025 excessmedian excess975')]:
    a=pd.DataFrame(rows,columns=cols.split())
    a['mode']=a['mode'].replace('null','constant')
    a.to_csv(out/(name+'.csv'),index=False,float_format='%.9g')
    print(a.groupby('mode').agg({'Rhat':'max','bulkESS':'min'}) if name=='diagnostics' else a.to_string(index=False))
