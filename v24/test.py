from pathlib import Path
import io,zipfile,base64,numpy as np,pandas as pd
from itertools import combinations
from scipy.special import expit
o=Path(__file__).resolve().parent
z=o.parent/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
a=pd.read_csv(zipfile.ZipFile(io.BytesIO(base64.b64decode(z.read_bytes()))).open('pair_decisions_v09.csv'))
a=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0")
out=[];sim=[];forests=[]
for label in ['main','n10','noMadre','noParacou','noRio']:
    k='main' if label=='noMadre' else label
    b=pd.read_csv(o.parent/'v23'/('records_'+k+'.csv'))
    if label=='noMadre':b=b[b.landscape_id!='Madre_Selva']
    b=b.reset_index(drop=True);b['row']=b.index
    d=a[a.count_total>=(10 if k=='n10' else 5)].merge(b,on=['landscape_id','taxon_key'],validate='m:1')
    n=d.count_total.values.astype(int);u=d.upper_count.values;off=d.effort_ratio.values
    A=pd.get_dummies(d.row,dtype=float).values;A/=A.sum(axis=0)
    def share(x):return (100*x/(x+off*(n-x)))@A
    assert np.allclose(share(u),b.y)
    f,labels=pd.factorize(b.landscape_id);F=len(labels)
    mat=b.pivot(index='landscape_id',columns='taxon_key',values='row')
    rows=[];ix=[];allpairs=[]
    for i,j in combinations(mat.columns,2):
        g=mat[[i,j]].dropna().values.astype(int)
        allpairs.extend(g)
        if len(g)<3:continue
        for l,r in g:
            rows.append([i,j,labels[f[l]],l,r,len(ix)])
        ix.append(len(g))
    pairs=pd.DataFrame(rows,columns=['a','b','forest','l','r','id'])
    L,R=pairs.l.values,pairs.r.values
    G=pd.get_dummies(pairs.id,dtype=float).values
    H=np.eye(F)[f[L]]
    i,j=np.array(allpairs).T
    B=np.eye(F)[f[i]];B/=B.sum(axis=0)
    J=(np.ones((F,F))-np.eye(F))/(F-1)
    # No test forest contributes to the baseline or focal training average.
    def evaluate(y,real=False):
        dif=y[:,L]-y[:,R];gap=abs(dif)
        def loo(x):return ((x@G)@G.T-x)/(np.array(ix)[pairs.id]-1)
        pred=loo(dif);width=loo(gap)
        base=(abs(y[:,i]-y[:,j])@B)@J@H.T
        hit=(1+np.sign(np.round(dif,10))*np.sign(np.round(pred,10)))/2
        mask=(gap>1e-10).astype(float)
        mae=abs(width-gap);naive=abs(base-gap)
        metrics=[hit,mae,naive,naive-mae]
        m=np.stack([(x*mask)@H/(mask@H) for x in metrics],axis=-1)
        if real:
            for forest,z1,t in zip(labels,m[0],(mask@H)[0]):forests.append([label,forest,int(t),*z1])
            q=pairs.copy()
            for col,v in zip(['observed','pred_signed','width','baseline','hit','error'],[dif,pred,width,base,hit,mae]):q[col]=v[0]
            q=q[mask[0]>0].copy()
            if label=='main':q.to_csv(o/'heldout.csv',index=False)
            correct=q[q.hit==1]
            out.append([label,F,len(b),b.taxon_key.nunique(),q.id.nunique(),len(q),*m[0].mean(0),correct.groupby('forest').error.mean().mean(),correct.forest.nunique()])
        return m.mean(axis=1)
    obs=evaluate(share(u)[None,:],True)[0]
    if label not in ['main','n10','noMadre']:continue
    code=pd.factorize(d.taxon_key)[0];lo=np.full(max(code)+1,-22.);hi=-lo
    for _ in range(65):
        mid=(hi+lo)/2
        pr=expit(mid[code]+np.log(off))
        mask=np.bincount(code,n*pr-u)>0
        hi=np.where(mask,mid,hi);lo=np.where(mask,lo,mid)
    pr=np.clip(pr,1e-7,1-1e-7)
    for rho in [0,.144]:
        rng=np.random.default_rng(20261216);values=[]
        for _ in range(50):
            p=rng.beta(pr*(1/rho-1),(1-pr)*(1/rho-1),(100,len(pr))) if rho else pr
            values.append(evaluate(share(rng.binomial(n,p,size=(100,len(pr))))))
        v=np.vstack(values)
        assert np.isfinite(v).all()
        for t,name in enumerate(['rank','width_mae','baseline_mae','gain']):
            sim.append([label,rho,name,obs[t],v[:,t].mean(),*np.quantile(v[:,t],[.025,.975])])
for name,data,fields in [('summary',out,'scenario forests rows taxa pairs comparisons rank width_mae baseline_mae gain correct_rank_mae correct_forests'),('simulation',sim,'scenario rho metric observed mean lo hi'),('forests',forests,'scenario forest tests rank width_mae baseline_mae gain')]:
    table=pd.DataFrame(data,columns=fields.split())
    table.to_csv(o/(name+'.csv'),index=False)
    if name!='forests':print(table.head(8).round(3).to_string(index=False))
