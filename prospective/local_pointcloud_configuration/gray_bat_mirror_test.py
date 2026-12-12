"""Frozen within-track obstacle-centre mirror test. Horizontal geometry only."""
from pathlib import Path
import hashlib,json
import numpy as np
from scipy.io import loadmat
OUT=Path('gray_bat_mirror_output');OUT.mkdir(exist_ok=True)
PINS={'9_23.mat':'b71760449b3ce7e910a1c73b253a99892119d25f9f3b9c07db777b1021a1a1b9','9_23_singletons.mat':'814ca0cb604a0bcaf21a68bec340532936b2d9892a85043f8cd39189cdf07a5a','9_24_obsref.mat':'4e2a902d79ea9b26f2364f30ad57eaf7467bc4fd057fde88bb88d54053f77ca4','9_24_singletons_obsref.mat':'195e50e6635693c1070e3c92828273e22147306c9479611fa3d13232268ab3ae'}
R={'status':'START','scope':'Obstacle-night horizontal centre geometry only; no true 3D forest clearance, individual identity, or causal between-night contrast.','results':{}}
def save():
    (OUT/'receipt.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
    print('GRAY_MIRROR '+json.dumps(R,allow_nan=False),flush=True)
def centre_distance(path,obs):
    # Exact shortest horizontal distance to centre points over piecewise linear path.
    a=path[:-1];v=path[1:]-a
    delta=obs[None,:,:]-a[:,None,:]
    t=np.sum(delta*v[:,None,:],axis=-1)/np.maximum(np.sum(v*v,axis=1)[:,None],1e-20)
    diff=delta-np.clip(t,0,1)[...,None]*v[:,None,:]
    return float(np.sqrt(np.min(np.sum(diff*diff,axis=-1))))
def validate_tracks(x,n):
    assert x.ndim==2 and x.shape[1]==5 and np.isfinite(x).all()
    assert np.equal(x[:,:2],np.rint(x[:,:2])).all()
    ids=np.unique(x[:,1]);assert len(ids)==n
    for i in ids:assert (np.diff(x[x[:,1]==i,0])>0).all()
    return ids
def evaluate(x,obs,wall_origin,wall_normal,lo,hi,risk=.5,walltol=.25,phase=0):
    counts={k:0 for k in ['candidate_windows','incoming','straight_opportunity','both_in_envelope','both_same_side_wall','wall_matched']}
    tracks=[];pairs=[]
    for i in np.unique(x[:,1]):
        q=x[x[:,1]==i];cuts=np.r_[0,np.where(np.diff(q[:,0])!=1)[0]+1,len(q)]
        gains=[]
        for a,b in zip(cuts[:-1],cuts[1:]):
            for k in range(a+phase,b-18,19):
                counts['candidate_windows']+=1
                # Incoming displacement: six frames before the anchor.
                p=q[k+6,2:4];v=p-q[k,2:4];norm=np.linalg.norm(v)
                if norm<.3:continue
                counts['incoming']+=1
                straight=np.vstack([p,p+2*v])
                if np.linalg.norm(obs-p,axis=1).min()>1.5 or centre_distance(straight,obs)>risk:continue
                counts['straight_opportunity']+=1
                u=v/norm
                actual=q[k+6:k+19,2:4]
                rel=actual-p
                mirror=p+2*(rel@u)[:,None]*u-rel
                # Invariance check: reflection preserves each segment length and radial spread.
                assert np.allclose(np.linalg.norm(np.diff(actual,axis=0),axis=1),np.linalg.norm(np.diff(mirror,axis=0),axis=1),atol=1e-10)
                if not all(np.all((path>=lo-1e-10)&(path<=hi+1e-10)) for path in (actual,mirror)):continue
                counts['both_in_envelope']+=1
                da=(actual-wall_origin)@wall_normal;dm=(mirror-wall_origin)@wall_normal
                if not ((np.min(da)>=.5 and np.min(dm)>=.5) or (np.max(da)<=-.5 and np.max(dm)<=-.5)):continue
                counts['both_same_side_wall']+=1
                if abs(np.mean(abs(da))-np.mean(abs(dm)))>walltol:continue
                counts['wall_matched']+=1
                ca=centre_distance(actual,obs);cm=centre_distance(mirror,obs)
                gains.append(ca-cm);pairs.append((ca,cm))
        if gains:tracks.append({'track_id':int(i),'windows':len(gains),'mean_gain_m':float(np.mean(gains))})
    values=np.array([t['mean_gain_m'] for t in tracks])
    p=np.asarray(pairs).reshape(-1,2)
    n=len(values);w=len(p)
    mean=float(values.mean()) if n else None
    loo=float(((values.sum()-values)/(n-1)).min()) if n>1 else None
    support=n>=10 and w>=20
    return {'parameters':{'risk_m':risk,'walltol_m':walltol,'phase':phase},'gate_counts':counts,'scored_tracks':n,'scored_windows':w,'positive_tracks':int((values>0).sum()),'mean_track_gain_m':mean,'median_track_gain_m':float(np.median(values)) if n else None,'min_leave_track_mean_m':loo,'actual_median_centre_distance_m':float(np.median(p[:,0])) if w else None,'mirror_median_centre_distance_m':float(np.median(p[:,1])) if w else None,'actual_median_radius_subtracted_distance_m':float(np.median(p[:,0])-.0615) if w else None,'mirror_median_radius_subtracted_distance_m':float(np.median(p[:,1])-.0615) if w else None,'actual_within_radius':int((p[:,0]<=.0615).sum()),'mirror_within_radius':int((p[:,1]<=.0615).sum()),'support':bool(support),'positive_screen':bool(support and mean>0 and (values>0).sum()>n/2 and loo>0),'track_results':tracks}
try:
    d={}
    for n,pin in PINS.items():
        p=Path('prior')/n
        with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==pin,n
        d[n]=loadmat(p)
    for n,k in [('9_23.mat',121),('9_23_singletons.mat',37),('9_24_obsref.mat',100),('9_24_singletons_obsref.mat',41)]:validate_tracks(d[n]['batsS'],k)
    s=d['9_24_singletons_obsref.mat'];g=d['9_24_obsref.mat']
    obs=s['mu_obs'];wall=s['wall']
    assert obs.shape==(18,3) and wall.shape==(5,3)
    assert np.isfinite(obs).all() and np.isfinite(wall).all()
    R['geometry_equality']={}
    for key,u,v in [('centres',obs,g['mu_obs']),('wall',wall,g['wall'])]:
        assert u.shape==v.shape and np.isfinite(v).all()
        delta=u-v
        distances=np.linalg.norm(u[:,None,:]-v[None,:,:],axis=2)
        up=np.linalg.norm(u[:,None,:]-u[None,:,:],axis=2)
        vp=np.linalg.norm(v[:,None,:]-v[None,:,:],axis=2)
        R['geometry_equality'][key]={'shape':list(u.shape),'exact':bool(np.array_equal(u,v)),'max_abs_xyz_m':float(np.max(np.abs(delta))),'max_abs_xy_m':float(np.max(np.abs(delta[:,:2]))),'max_row_distance_m':float(np.max(np.linalg.norm(delta,axis=1))),'nearest_order_matches':int((np.argmin(distances,axis=1)==np.arange(len(u))).sum()),'max_pairwise_distance_difference_m':float(np.max(np.abs(up-vp)))}
    save()
    assert all(z['max_abs_xyz_m']<=1e-8 and z['nearest_order_matches']==z['shape'][0] for z in R['geometry_equality'].values()),'within-night geometry mismatch exceeds numerical tolerance'
    obs=obs[:,:2];wall=wall[:,:2]
    assert len(np.unique(obs,axis=0))==18
    origin=wall.mean(axis=0);_,_,v=np.linalg.svd(wall-origin,full_matrices=False)
    normal=v[1];res=np.abs((wall-origin)@normal)
    R['geometry']={'centres':len(obs),'wall_ref_count':len(wall),'wall_ref_max_residual_m':float(res.max()),'wall_axis_xy':v[0].tolist(),'obstacle_xy_range':np.stack([obs.min(0),obs.max(0)]).tolist()}
    assert res.max()<=.5
    xy=np.vstack([s['batsS'][:,2:4],g['batsS'][:,2:4]])
    lo=xy.min(0);hi=xy.max(0)
    R['geometry']['recorded_envelope']=[lo.tolist(),hi.tolist()]
    for label,x in [('singleton',s['batsS']),('group',g['batsS'])]:
        R['results'][label]={}
        for name,opts in [('primary',{}),('risk_030',{'risk':.3}),('risk_075',{'risk':.75}),('wall_010',{'walltol':.1}),('wall_050',{'walltol':.5}),('phase_6',{'phase':6}),('phase_12',{'phase':12})]:
            R['results'][label][name]=evaluate(x,obs,origin,normal,lo,hi,**opts)
        save()
    R['status']='ANALYSIS_COMPLETE';save()
except Exception as e:
    R.update(status='SOURCE_OR_QC_STOP',error_type=type(e).__name__,error=str(e)[:400]);save();raise
