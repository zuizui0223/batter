"""Pooled Silva 2020 habitat table; no plot-level or causal interpretation."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.special import logsumexp
from scipy.optimize import minimize
p=Path(sys.argv[1] if len(sys.argv)>1 else '/mnt/data')
f=pd.read_csv(p/'silva2020_table1.csv'); t=pd.read_csv(p/'silva_matched_traits.csv')
cols=['u','lm','um','sc']; cf=['cf_'+c for c in cols]; fr=['f_'+c for c in cols]
f['valid']=(f[cf].sum(axis=1)==f.cf_total)&(f[fr].sum(axis=1)==f.f_total)
d=f.merge(t,on='species',validate='one_to_one'); d['genus']=d.species.str.split('_').str[0];d.loc[d.species.isin(['artibeus_cinereus','artibeus_gnomus']),'genus']='dermanura'
# Printed groups in the field paper, not trait-guild labels. All admitted taxa Phyllostomidae.
sub={'carollia':'Carolliinae','rhinophylla':'Carolliinae','artibeus':'Stenodermatinae','dermanura':'Stenodermatinae','mesophylla':'Stenodermatinae','gardnerycteris':'Phyllostominae','phyllostomus':'Phyllostominae','tonatia':'Phyllostominae','trachops':'Phyllostominae','hsunycteris':'Glossophaginae','lophostoma':'Phyllostominae','phylloderma':'Phyllostominae'}
d['sub']=d.genus.map(sub);assert d['sub'].notna().all()
d[['fl','d3','d5']]=np.log(np.c_[d.FL,d.LD3/d.FL,d.LD5/d.FL])
def run(g,split,endpoint):
    g=g.reset_index(drop=True)
    if len(g)<8 or g.genus.nunique()<4:return {'status':'support_stop','n':len(g),'genera':g.genus.nunique()}
    a=g[cf].values; b=g[fr].values
    if endpoint=='two':a=np.c_[a[:,0],a[:,1:].sum(1)];b=np.c_[b[:,0],b[:,1:].sum(1)]
    y=b/b.sum(1)[:,None];o=np.log(a+.5);q=a.shape[1]-1
    out=[]
    for label,test in g.groupby(split):
        te=test.index.to_numpy();tr=np.setdiff1d(np.arange(len(g)),te)
        if len(tr)<6 or g.iloc[tr].genus.nunique()<3:continue
        assert not set(g.iloc[tr][split])&set(g.iloc[te][split])
        cats=pd.get_dummies(g[['genus','sub']],dtype=float).values
        features=g[['fl','d3','d5']].values;mu=features[tr].mean(0);sd=features[tr].std(0);x=(features-mu)/np.where(sd>1e-12,sd,1.)
        design=[np.ones((len(g),1)),np.c_[np.ones(len(g)),cats],np.c_[np.ones(len(g)),cats,x[:,:1]],np.c_[np.ones(len(g)),cats,x]]
        pred=[]
        for X in design:
            Xt=X[tr];k=X.shape[1];pen=np.ones((k,q));pen[0]=0
            def obj(v):
                B=v.reshape(k,q);z=o[tr]+np.c_[np.zeros(len(tr)),Xt@B];lp=z-logsumexp(z,axis=1)[:,None];pr=np.exp(lp)
                return float(-(y[tr]*lp).sum()+.5*(pen*B*B).sum()),(Xt.T@(pr[:,1:]-y[tr,1:])+pen*B).ravel()
            ans=minimize(obj,np.zeros(k*q),jac=True,method='BFGS',options={'gtol':1e-10,'maxiter':1000});assert np.max(np.abs(obj(ans.x)[1]))<1e-6
            # Independent alternate optimizer objective audit.
            alt=minimize(obj,np.zeros(k*q),jac=True,method='L-BFGS-B',options={'gtol':1e-11,'ftol':1e-15,'maxiter':2000});assert abs(obj(ans.x)[0]-obj(alt.x)[0])<1e-8
            z=o[te]+np.c_[np.zeros(len(te)),X[te]@ans.x.reshape(k,q)];lp=z-logsumexp(z,axis=1)[:,None];pred.append(np.exp(lp))
        for j,i in enumerate(te):
            pr=np.array([p[j] for p in pred]);loss=-(np.log(pr)*y[i]).sum(1);err=np.abs(pr[:,1:].sum(1)-y[i,1:].sum())
            out.append({'species':g.at[i,'species'],'genus':g.at[i,'genus'],'observed':y[i].tolist(),'cf_counts':a[i].tolist(),'fragment_counts':b[i].tolist(),'pred':pr.tolist(),'ce':loss.tolist(),'mae_upper':err.tolist()})
    if not out:return {'status':'no_folds'}
    losses=np.array([r['ce'] for r in out]);err=np.array([r['mae_upper'] for r in out]);groups=np.array([r['genus'] for r in out]);gains=losses[:,:3]-losses[:,3,None];gs=np.unique(groups);loo=np.array([gains[groups!=h].mean(0) for h in gs]);positive_genus=np.array([(gains[groups==h].mean(0)>0) for h in gs]).sum(0);gate=bool(len(out)==len(g) and np.all(gains.mean(0)[[0,2]]>0) and np.all(positive_genus[[0,2]]>len(gs)/2) and np.all(loo[:,[0,2]]>0))
    return {'status':'executed','n':len(g),'scored':len(out),'genera':len(gs),'ce':losses.mean(0).tolist(),'mae_upper':err.mean(0).tolist(),'D_gain_vs_HTS':gains.mean(0).tolist(),'D_positive_genera_vs_HTS':positive_genus.tolist(),'D_loo_min_vs_HTS':loo.min(0).tolist(),'D_loo_max_vs_HTS':loo.max(0).tolist(),'gate':gate,'rows':out}
res={'source':'Silva et al. 2020 HTML Table 1; exact printed rows, blank count cells zero','source_audit':{'rows':len(f),'inconsistent':f.loc[~f.valid,'species'].tolist(),'transcribed_totals':f[cf+['cf_total']+fr+['f_total']].sum().to_dict(),'published_totals':[1046,92,110,61,1308,1316,170,238,45,1769]},'settings':{}}
for name,cut,n in [('primary',5,1),('counts10',10,1),('specimens2',5,2),('both',10,2)]:
 g=d[d.valid&d.flag.eq('ok')&d.cf_total.ge(cut)&d.f_total.ge(cut)&d.n.ge(n)].copy();res['settings'][name]={'species':g.species.tolist(),'genera':g.genus.nunique(),'counts':g[['cf_total','f_total']].sum().tolist(),'results':{}}
 for split in ['species','genus']:
  for endpoint in ['two','four']:
   r=run(g,split,endpoint);res['settings'][name]['results'][split+'_'+endpoint]=r;print(name,split,endpoint,{k:v for k,v in r.items() if k!='rows'})
(p/'fragment_digit_results.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
