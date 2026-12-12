"""Physical trajectory/return synchronization gate. No biological fitting."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import laspy,requests
OUT=Path('ray_sync_output');OUT.mkdir(exist_ok=True)
BASE='https://dap.ceda.ac.uk/neodc/forestscan/data/french_guiana/nourages/ALS-Nouragues-2019-PerPlot/'
R={'status':'START','limits':['Nominal GPS-week times and numeric XYZ frame; no fitted time or horizontal offset.','Antenna/scanner lever arm, attitude and beam footprint not calibrated.','Multi-return collinearity tests approximate geometry only, not free-air volume.'],'sources':{},'controls':{},'source_results':[]}
def save():
    (OUT/'receipt.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
    print('RAY_SYNC '+json.dumps(R,allow_nan=False),flush=True)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def get(name,cap):
    p=OUT/Path(name).name
    with requests.get(BASE+name,stream=True,timeout=(30,90),headers={'Accept-Encoding':'identity'}) as q:
        q.raise_for_status()
        n=0
        with p.open('wb') as f:
            for b in q.iter_content(1024*1024):
                n+=len(b)
                if n>cap:raise ValueError('download cap')
                f.write(b)
    R['sources'][name]={'bytes':n,'sha256':sha(p)}
    return p
def quant(x):
    return {'n':len(x),'median':float(np.median(x)),'p95':float(np.quantile(x,.95)),'min':float(x.min()),'max':float(x.max())} if len(x) else {'n':0}
try:
    p=get('nouragues/313750_446500.laz',50_000_000)
    assert sha(p)=='5a1f6288737edfefafda4214e4c6fe31b85af2fa7b250acaa6324c5a128e2190'
    chunks=[]
    with laspy.open(p) as f:
        assert f.header.point_count==5930282 and int(f.header.global_encoding.value)==0
        count=0;excluded=0
        for a in f.chunk_iterator(500000):
            t=np.asarray(a.gps_time);rn=np.asarray(a.return_number);nr=np.asarray(a.number_of_returns)
            use=(~np.asarray(a.withheld,dtype=bool))&np.isfinite(t)&(rn>=1)&(rn<=nr)&(nr>=1)
            count+=len(t);excluded+=int((~use).sum())
            chunks.append(np.column_stack((np.asarray(a.point_source_id)[use],t[use],rn[use],nr[use],np.asarray(a.x)[use],np.asarray(a.y)[use],np.asarray(a.z)[use],np.asarray(a.scan_angle_rank)[use])))
    assert count==5930282
    a=np.concatenate(chunks);del chunks
    a=a[np.lexsort((a[:,2],a[:,1],a[:,0]))]
    same=(a[1:,0]==a[:-1,0])&(a[1:,1]==a[:-1,1])
    st=np.r_[0,np.flatnonzero(~same)+1];en=np.r_[st[1:],len(a)]
    size=en-st
    bad=np.r_[False,same&((a[1:,2]!=a[:-1,2]+1)|(a[1:,3]!=a[:-1,3]))]
    comp=(size==a[st,3])&(a[st,2]==1)&(a[en-1,2]==size)&(np.add.reduceat(bad.astype(np.int8),st)==0)
    multi=comp&(size>=2)
    i=st[multi];k=en[multi]-1
    sep=np.linalg.norm(a[k,4:7]-a[i,4:7],axis=1)
    i=i[sep>=3];k=k[sep>=3]
    R['pulse_inventory']={'raw_records':count,'excluded_records':excluded,'groups':len(st),'complete_groups':int(comp.sum()),'complete_multi_groups':int(multi.sum()),'eligible_multi_ge3m':len(i),'incomplete_or_inconsistent_groups':int((~comp).sum())}
    sample=[]
    for src in np.unique(a[i,0]):
        u=np.flatnonzero(a[i,0]==src)
        if len(u)<100:
            R['source_results'].append({'source_id':int(src),'eligible_pulses':len(u),'status':'BELOW_100'})
            continue
        sel=u[np.linspace(0,len(u)-1,min(len(u),1000),dtype=int)]
        sample.extend(sel.tolist())
        R['source_results'].append({'source_id':int(src),'eligible_pulses':len(u),'sampled_pulses':len(sel),'status':'SAMPLED'})
    sample=np.asarray(sample,dtype=int)
    assert len(sample)>=300
    first=a[i[sample]].copy();last=a[k[sample]].copy()
    del a,i,k
    t=first[:,1]
    R['sampled_pulses']=len(t);R['sampled_sources']=len(np.unique(first[:,0]));save()
    tr=get('Trajectos_Nouragues_2019.txt',400_000_000)
    assert tr.stat().st_size==362412138
    with tr.open('rb') as f:
        assert hashlib.sha256(f.read(65536)).hexdigest()=='41db3563ee862c1b67c5eddcb3b42e7164d9d6d931d6a2d950dd13459fd9cd14'
        f.seek(-65536,2)
        assert hashlib.sha256(f.read()).hexdigest()=='ce1544edf1bd6cf039d99e6c5f3dec25f0762982d084521e9df4e5ecc81ab839'
    wanted=['Time[s]','Easting[m]','Northing[m]','Height[m]','Roll[deg]','Pitch[deg]','Yaw[deg]']
    ts=[];prev=None;n=0;max_gap=0
    for df in pd.read_csv(tr,sep=r'\s+',chunksize=250000):
        assert list(df.columns)==wanted
        b=df.to_numpy(float);assert np.isfinite(b).all()
        t0=b[:,0];gap=np.diff(t0)
        assert (gap>0).all()
        if prev is not None:
            assert t0[0]>prev
            max_gap=max(max_gap,float(t0[0]-prev))
        prev=t0[-1];n+=len(t0);max_gap=max(max_gap,float(gap.max()))
        v=(t0>=t.min()-2)&(t0<=t.max()+2)
        if v.any():ts.append(b[v])
    b=np.concatenate(ts)
    R['trajectory']={'total_rows':n,'local_rows':len(b),'local_time_range':[float(b[0,0]),float(b[-1,0])],'global_max_gap_s':max_gap,'local_max_gap_s':float(np.diff(b[:,0]).max()),'local_height_range_m':[float(b[:,3].min()),float(b[:,3].max())]}
    def score(shift):
        q=t+shift
        ix=np.searchsorted(b[:,0],q,side='right')-1
        ok=(ix>=0)&(ix<len(b)-1)
        ix=np.clip(ix,0,len(b)-2)
        gap=b[ix+1,0]-b[ix,0];ok&=gap<=.02
        w=(q-b[ix,0])/gap
        origin=b[ix,1:4]+w[:,None]*(b[ix+1,1:4]-b[ix,1:4])
        v=first[:,4:7]-origin
        dist=np.linalg.norm(v,axis=1)
        ok&=np.isfinite(dist)&(dist>0)
        unit=v/np.maximum(dist[:,None],1e-12)
        direction=last[:,4:7]-first[:,4:7]
        res=np.linalg.norm(np.cross(direction,unit),axis=1)
        forward=np.sum(direction*unit,axis=1)>0
        down=v[:,2]<0
        angle=np.degrees(np.arctan2(np.linalg.norm(v[:,:2],axis=1),-v[:,2]))
        diff=np.abs(angle-np.abs(first[:,7]))
        return ok,res,forward,down,dist,diff,gap
    scores={s:score(s) for s in (0,-1,1)}
    common=np.logical_and.reduce([x[0] for x in scores.values()])
    R['common_time_support']=int(common.sum());assert common.sum()>0
    for s,(ok,res,fw,dn,dist,diff,gap) in scores.items():
        R['controls'][str(s)]={'time_support':int(ok.sum()),'fraction_time_support':float(ok.mean()),'lateral_residual_m':quant(res[ok]),'lateral_residual_common_support_m':quant(res[common]),'fraction_forward':float(fw[ok].mean()) if ok.any() else None,'fraction_down':float(dn[ok].mean()) if ok.any() else None,'fraction_range50_2000m':float(((dist[ok]>=50)&(dist[ok]<=2000)).mean()) if ok.any() else None,'range_m':quant(dist[ok]),'scan_angle_abs_diff_deg':quant(diff[ok]),'time_bracket_s':quant(gap[ok])}
    ok,res,fw,dn,dist,diff,gap=scores[0]
    for z in R['source_results']:
        if z['status']!='SAMPLED':continue
        v=ok&(first[:,0]==z['source_id'])
        z['time_support']=int(v.sum());z['lateral_residual_m']=quant(res[v]);z['forward_fraction']=float(fw[v].mean()) if v.any() else None
    ss=[x for x in R['source_results'] if x['status']=='SAMPLED']
    z=R['controls']['0']
    linepass=sum(x['time_support']>=100 and x['lateral_residual_m'].get('median',1e9)<=.15 for x in ss)
    R['source_line_pass_fraction']=linepass/len(ss)
    criteria={'at_least_3_lines':len(ss)>=3,'time_support_ge90pct':z['fraction_time_support']>=.9,'common_support_ge90pct':common.mean()>=.9,'forward_down_ge99pct':z['fraction_forward']>=.99 and z['fraction_down']>=.99,'range_ge99pct':z['fraction_range50_2000m']>=.99,'median_le0p10m':z['lateral_residual_m']['median']<=.10,'p95_le0p50m':z['lateral_residual_m']['p95']<=.50,'linepass_ge80pct':linepass/len(ss)>=.8,'beats_both_shift_controls':all(z['lateral_residual_common_support_m']['median']<R['controls'][str(s)]['lateral_residual_common_support_m']['median'] for s in (-1,1))}
    R['criteria']={k:bool(v) for k,v in criteria.items()}
    R['status']='APPROXIMATE_RAY_SYNC_PASS' if all(criteria.values()) else 'RAY_SYNC_GATE_FAIL'
    pd.DataFrame({'source_id':first[:,0].astype(int),'gps_time':t,'endpoint_sep_m':np.linalg.norm(last[:,4:7]-first[:,4:7],axis=1),'time_support':ok,'lateral_residual_m':res,'shift_minus1_residual_m':scores[-1][1],'shift_plus1_residual_m':scores[1][1],'common_support':common}).to_csv(OUT/'pulse_diagnostics.csv',index=False)
    p.unlink();tr.unlink();save()
except Exception as e:R.update(status='SOURCE_OR_QC_STOP',error_type=type(e).__name__,error=str(e)[:350]);save();raise
