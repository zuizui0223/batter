"""Extra validation, rerun exact permutations leaving each eligible forest out."""
from exact import *
names=[]
parts=[]
obs=[]
nf=np.zeros(N,dtype=np.int16)
for name,h in b.groupby('landscape_id'):
    local=np.zeros((N,3))
    cnt=np.zeros(N,dtype=np.int16)
    for label,t in h.groupby('panel_id'):
        if len(t)<3:
            continue
        panel,valid,focals,sides,m=local_stat(t)
        local+=panel
        cnt+=valid
    if np.any(cnt):
        valid=cnt>0
        nf+=valid
        names.append(name)
        parts.append((local/np.maximum(1,cnt)[:,None],valid))
sums=sum(x for x,v in parts)
stat=sums/nf[:,None]
r0=[]
for name,(val,elig) in zip(names,parts):
    x=(sums[:,0]-val[:,0])/(nf-elig)
    tail=np.sum(x>=x[0]-1e-10)
    r0.append([name,x[0],x.mean(),tail,N,tail/N,np.min(nf-elig),np.max(nf-elig)])
outcols='removed observed nullmean upper_count assignments tail min_forests max_forests'.split()
r0=pd.DataFrame(r0,columns=outcols)
print(r0.to_string(index=False))
r0.to_csv(out/'exact_loo.csv',index=False)
mask=nf==nf[0]
print('fixed N',np.sum(mask),np.sum(stat[mask,0]>=stat[0,0]-1e-10),np.mean(stat[mask,0]>=stat[0,0]-1e-10))
# Verify compressed assignments and hierarchical statistic against the original implementation
sys.path.insert(0,str(root/'v28'))
import permutation
assert taxa==permutation.ratios.index.tolist()
idx=np.r_[0,N-1,np.random.default_rng(20261216).integers(N,size=500)]
j=idx.copy()
arr=np.zeros((len(idx),len(taxa)))
for m in choices:
    arr[:,m[0]]=r[m[j%len(m)]]
    j//=len(m)
compare,nn=permutation.statistic(arr)
assert np.array_equal(nf[idx],nn)
assert np.max(np.abs(compare-stat[idx]))<1e-10
print(len(idx),'permutation agreement, max discrepancy',np.max(np.abs(compare-stat[idx])))
