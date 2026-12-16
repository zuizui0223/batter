"""Post-hoc reference distributions. Rebuild both sides of each anchor after shuffling."""
import numpy as np
import pandas as pd
from support import balanced, out

N=9999
rng=np.random.default_rng(20261216)
t=balanced(5)
rr=pd.concat([t.set_index('taxon_'+a)['ratio_'+a] for a in ('hi','lo')])
assert rr.groupby(level=0).nunique().max()==1
ratios=rr.groupby(level=0).first()
gen=ratios.index.str.split('_').str[0].to_numpy()
groups=[np.flatnonzero(gen==g) for g in np.unique(gen)]

def avg(x,axis=1):
    n=np.isfinite(x).sum(axis=axis)
    return np.nansum(x,axis=axis)/np.where(n==0,np.nan,n)

def statistic(R):
    forests=[]
    for _,h in t.groupby('forest'):
        panels=[]
        for _,g in h.groupby('panel'):
            taxa=sorted(set(g.taxon_hi)|set(g.taxon_lo))
            if len(taxa)<3:continue
            nr=len(taxa)
            ix={a:i for i,a in enumerate(taxa)}
            i,j=g.taxon_hi.map(ix).to_numpy(),g.taxon_lo.map(ix).to_numpy()
            gap=(g.y_hi-g.y_lo).values*100
            vals=np.zeros((nr,nr,3))
            vals[i,j]=np.column_stack([abs(gap),gap,g.expected])
            vals[j,i]=np.column_stack([abs(gap),-gap,1-g.expected])
            r=R[:,ratios.index.get_indexer(taxa)]
            dif=r[:,:,None]/r[:,None,:]
            contributions=[]
            for higher in (True,False):
                # focal species has higher assigned R on one side, lower on the other
                if higher:
                    near=(dif>1)&(dif<=1.05)
                    far=(dif>1.05)
                    z=vals
                else:
                    near=(dif<1)&(dif>=1/1.05)
                    far=(dif<1/1.05)
                    z=vals.transpose(1,0,2)
                def mean(mask):
                    den=mask.sum(axis=2,keepdims=True)
                    return np.einsum('bij,ijv->biv',mask,z)/np.where(den>0,den,np.nan)
                contributions.append(mean(far)-mean(near))
            panel=avg(np.stack(contributions,axis=1))
            panels.append(avg(panel))
        if panels:forests.append(avg(np.stack(panels,axis=1)))
    f=np.stack(forests,axis=1)
    return avg(f),np.isfinite(f[:,:,0]).sum(axis=1)

def generate(mode):
    a=np.tile(ratios.values,(N+1,1))
    for ids in (groups if mode=='within_genus' else [np.arange(len(gen))]):
        if len(ids)<2:continue
        a[1:,ids]=ratios.values[ids][rng.random((N,len(ids))).argsort(axis=1)]
    parts=[statistic(x) for x in np.array_split(a,20)]
    return tuple(np.concatenate(y) for y in zip(*parts))

if __name__=='__main__':
    truth=pd.read_csv(out/'separation.csv').query("min_n==5 and subset=='all'").set_index('outcome')
    results=[]
    for mode in ['all_taxa','within_genus']:
        stats,nf=generate(mode)
        assert nf[0]==11 and np.isfinite(stats).all()
        for key,v in zip(['absolute','signed','expected'],stats.T):
            assert np.isclose(v[0],truth.loc[key,'far_minus_near'])
            ref=v[1:]
            p=(1+sum(ref>=v[0]-1e-10))/(N+1)
            results.append([mode,key,v[0],N,ref.mean(),*np.quantile(ref,[.025,.975]),p,
                            nf[1:].min(),np.median(nf[1:]),nf[1:].max()])
    s=pd.DataFrame(results,columns=('shuffle outcome observed permutations mean q025 q975 upper_tail '
                                  'min_forests median_forests max_forests').split())
    print(s.round(5).to_string(index=False))
    s.to_csv(out/'permutation.csv',index=False)
