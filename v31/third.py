"""Within-Amanã switches in detection. Keep all focal species and survey counts fixed."""
import sys,sqlite3
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.spatial.distance import cdist
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import archive,z
cols=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
t=archive.query('joint_JDF==1 and digit_unflagged==1')[['taxon_key']+cols].drop_duplicates().set_index('taxon_key').sort_index()
assert len(t)==29 and t.index.is_unique
D=cdist(t/t.std(),t/t.std())
db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
x=pd.read_sql("select * from native_observations where view_id='amana_capture_annex'",db)
x['key']=x.taxon_original.str.lower().str.replace(' ','_',regex=False)
n=x.groupby(['panel_id','key'])['count'].sum().unstack().reindex(columns=t.index,fill_value=0)
pairs=pd.read_csv(out/'pairs.csv')
pairs=pairs[(pairs.forest=='Amana')&pairs.A.isin(t.index)&pairs.B.isin(t.index)]
rng=np.random.default_rng(311216)
batchdata={}
for batch in range(20):
    P=rng.permuted(np.tile(np.arange(len(t)),(10000,1)),axis=1)
    if batch==0: P[0]=np.arange(len(t))
    if not batch: rows=[];summary=[]
    blocks={}
    for (cut,p,q),d in pairs.groupby(['cut','p','q']):
        i=t.index.get_indexer(d.A);j=t.index.get_indexer(d.B)
        assert np.all(n.loc[p].values[i]>=cut) and np.all(n.loc[q].values[j]>=cut)
        X=np.maximum(D[P[:,i,None],P[:,None,:]],D[P[:,j,None],P[:,None,:]])
        X[:,np.arange(len(i)),i]=np.inf
        X[:,np.arange(len(i)),j]=np.inf
        H=X.argsort(axis=2,kind='stable')[:,:,:3]
        assert not ((H==i[None,:,None])|(H==j[None,:,None])).any()
        for limit in [1,5]:
            def found(panel): return n.loc[panel].values[H]>=limit
            a,b=found(p),found(q)
            # Aggregate repeated habitat contrasts first within each pair-candidate.
            signs=b.astype(int)-a.astype(int)
            for l,r in enumerate(d.itertuples()):
                tag=(cut,limit,r.family,r.A,r.B)
                if tag not in blocks:
                    blocks[tag]=[H[:,l],np.zeros((len(P),3)),np.zeros((len(P),3))]
                ids,sums,counts=blocks[tag]
                assert np.array_equal(ids,H[:,l])
                sums+=signs[:,l]*r.change
                counts+=abs(signs[:,l])
            s=b.any(axis=2).astype(int)-a.any(axis=2)
            if batch: continue
            k=abs(s).sum(axis=1)
            delta=s*d.change.to_numpy()
            valid=k>0
            means=delta.sum(axis=1)[valid]/k[valid]
            for l,r in enumerate(d.itertuples()):
                keys=t.index[H[0,l]]
                rows.append(dict(cut=cut,p=p,q=q,limit=limit,A=r.A,B=r.B,candidates='|'.join(keys),first='|'.join(keys[a[0,l]]),second='|'.join(keys[b[0,l]]),switch=s[0,l],gap_detected_minus_other=delta[0,l] if s[0,l] else None))
            summary.append(dict(cut=cut,p=p,q=q,limit=limit,eligible=len(d),switches=k[0],expand=(delta[0]>0).sum(),valid_random=valid.sum()-int(valid[0]),mean=means[0] if valid[0] else None,p_upper=(means>=means[0]-1e-8).mean() if valid[0] else None))
    if not batch: pd.DataFrame(rows).to_csv(out/'switches.csv',index=False)
    if not batch: pd.DataFrame(summary).to_csv(out/'third_summary.csv',index=False)
    results=[]
    for cut,limit,family in sorted({tag[:3] for tag in blocks}):
        ntri=np.zeros(len(P),int)
        total=np.zeros(len(P))
        for tag,(ids,sums,counts) in blocks.items():
            if tag[:3]!=(cut,limit,family): continue
            total+=(sums/np.maximum(counts,1)).sum(axis=1)
            ntri+=(counts>0).sum(axis=1)
        batchdata.setdefault((cut,limit,family),[]).append((total,ntri))
# Individual candidates may switch even if some neighbor is always detected.
individual=[]
for row in rows:
    for key in row['candidates'].split('|'):
        u,v=n.loc[[row['p'],row['q']],key].astype(int)
        sign=int(v>=row['limit'])-int(u>=row['limit'])
        if not sign: continue
        r=pairs[(pairs.cut==row['cut'])&(pairs.p==row['p'])&(pairs.q==row['q'])&(pairs.A==row['A'])&(pairs.B==row['B'])]
        individual.append({**{k:row[k] for k in ['cut','p','q','limit','A','B']},'third':key,'n1':u,'n2':v,'gap_detected_minus_other':sign*r.change.item()})
pd.DataFrame(individual).to_csv(out/'individual.csv',index=False)
results=[]
for (cut,limit,family),parts in batchdata.items():
    total,ntri=map(np.concatenate,zip(*parts))
    valid=ntri>0
    score=total[valid]/ntri[valid]
    same=ntri==ntri[0]
    matched=total[same]/max(1,ntri[0])
    results.append(dict(cut=cut,limit=limit,family=family,triads=ntri[0],same_random=same.sum()-1,p_same=(matched>=matched[0]-1e-8).mean() if valid[0] else None,mean=score[0] if valid[0] else None,valid_random=valid.sum()-int(valid[0]),p_upper=(score>=score[0]-1e-8).mean() if valid[0] else None))
pd.DataFrame(results).to_csv(out/'triads.csv',index=False)
