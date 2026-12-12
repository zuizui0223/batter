"""Pinned public MAT source and geometry schema only; no behavioral score."""
from pathlib import Path
import hashlib,json,io
import requests,numpy as np
from scipy.io import loadmat
OUT=Path('gray_bat_intake_output');OUT.mkdir(exist_ok=True)
REF='1141cf57d1e09994ba7940a2f031be3b6973df26'
BASE='https://raw.githubusercontent.com/eighdiaung/Agent-based-modeling-of-gray-bat-flight/'+REF+'/'
PINS={'9_23.mat':(105924,'22a84118199b32f543ddb684cbf9ac6419101567'),'9_23_singletons.mat':(31619,'833e860b041bf186a0550c358857b97d92645b2d'),'9_24_obsref.mat':(167407,'5cbc127a4612958f241bfd4987838834210cab35'),'9_24_singletons_obsref.mat':(63115,'8e39e57d91d011ffc2769b4b58a13f8b0cccc075')}
r={'status':'START','source_commit':REF,'scope':'Source schema only; no clearance or movement effect calculated.','files':{}}
def q(a):
    return [float(a.min()),float(a.max())] if len(a) else []
def save():
    (OUT/'receipt.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print('GRAY_SOURCE '+json.dumps(r,allow_nan=False),flush=True)
try:
    all_obstacles=[]
    for n,(size,gitsha) in PINS.items():
        a=requests.get(BASE+n,timeout=(15,45));a.raise_for_status()
        b=a.content
        assert len(b)==size and hashlib.sha1(('blob '+str(size)+'\0').encode()+b).hexdigest()==gitsha
        (OUT/n).write_bytes(b)
        f=loadmat(io.BytesIO(b))
        s={'size':size,'git_blob_sha1':gitsha,'sha256':hashlib.sha256(b).hexdigest(),'variables':{}}
        for name,v in f.items():
            if name.startswith('__'):continue
            item={'shape':list(v.shape),'dtype':str(v.dtype)}
            if np.issubdtype(v.dtype,np.number):
                item['finite']=int(np.isfinite(v).sum());item['size']=v.size
                if v.ndim==2 and v.shape[1]==5 and len(v)>50:
                    item['column_ranges']=[q(v[np.isfinite(v[:,k]),k]) for k in range(5)]
                    ids=v[:,1]
                    if np.isfinite(v[:,:2]).all():
                        item['n_ids']=int(len(np.unique(ids)))
                        groups=[v[ids==i] for i in np.unique(ids)]
                        item['group_size_quantiles']=np.quantile([len(g) for g in groups],[0,.25,.5,.75,1]).tolist()
                        dt=np.concatenate([np.diff(np.sort(g[:,0])) for g in groups if len(g)>1])
                        item['time_delta_quantiles']=np.quantile(dt,[0,.01,.5,.99,1]).tolist() if len(dt) else []
                        item['nonpositive_sorted_time_deltas']=int((dt<=0).sum())
                        item['nonincreasing_source_groups']=sum(bool((np.diff(g[:,0])<=0).any()) for g in groups)
                if v.shape==(36,3):
                    all_obstacles.append((n,name,v))
                    item['column_ranges']=[q(v[:,k]) for k in range(3)]
                    item['pair_length_range_m']=q(np.linalg.norm(v[::2]-v[1::2],axis=1))
                    item['top_z_gt_bottom']=int((v[::2,2]>v[1::2,2]).sum())
                if v.shape==(5,3):item['wall_reference_column_ranges']=[q(v[:,k]) for k in range(3)]
            s['variables'][name]=item
        r['files'][n]=s
    r['obstacle_arrays']=[{'file':n,'variable':v} for n,v,_ in all_obstacles]
    r['obstacle_arrays_equal']=bool(len(all_obstacles)==2 and np.array_equal(all_obstacles[0][2],all_obstacles[1][2]))
    r['status']='SCHEMA_VERIFIED';save()
except Exception as e:
    r.update(status='SOURCE_OR_SCHEMA_STOP',error_type=type(e).__name__,error=str(e)[:500]);save();raise
