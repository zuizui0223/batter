"""Conservative first-return ray traversal on one fixed tile-centre volume.
A sampled no-hit voxel is NOT proven empty or flyable."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import cKDTree
from scipy.ndimage import label,generate_binary_structure
from numba import njit
import laspy,requests
OUT=Path('ray_line_validation_output');OUT.mkdir(exist_ok=True)
BASE='https://dap.ceda.ac.uk/neodc/forestscan/data/french_guiana/nourages/ALS-Nouragues-2019-PerPlot/'
SRC_IDS=np.array([40,42,44,45,46,47,48,49,50,51,52,53,54,69,71],dtype=np.int64)
R={'status':'START','source_pins':{},'resolutions':{},'scope':'Outcome-aware engineering followup; held-line scores not inspected before protocol.','limits':['Single tile centre; not a tower or ecological survey unit.','Only first-return beam segments before the endpoint; no-return pulses absent.','Sampled no-hit voxels are not proven empty or flyable. Unknown is never counted as empty.','Connected components are of discretized sampling evidence, not actual airspace connectivity.','Beam width, scanner lever arm, georeferencing and vegetation classification remain uncalibrated.']}
def save():
    (OUT/'receipt.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
    print('RAY_VOXEL '+json.dumps(R,allow_nan=False),flush=True)
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def get(name,cap,pin):
    p=OUT/Path(name).name
    with requests.get(BASE+name,stream=True,timeout=(30,90),headers={'Accept-Encoding':'identity'}) as q:
        q.raise_for_status();n=0
        with p.open('wb') as f:
            for b in q.iter_content(1024*1024):
                n+=len(b)
                if n>cap:raise ValueError('download cap')
                f.write(b)
    h=sha(p);assert h==pin
    R['source_pins'][name]={'bytes':n,'sha256':h}
    return p
@njit
def traversal(orig,end,line,lo,cell,nx,ny,nz):
    counts=np.zeros((nx,ny,nz),np.uint32)
    bits=np.zeros((nx,ny,nz),np.uint16)
    dims=np.array([nx,ny,nz],np.int64)
    hi=lo+cell*dims
    entered=0
    for r in range(len(orig)):
        a=orig[r];d=end[r]-a
        t0=0.;t1=1.;good=True
        for k in range(3):
            if abs(d[k])<1e-14:
                if a[k]<lo[k] or a[k]>=hi[k]:
                    good=False;break
            else:
                v0=(lo[k]-a[k])/d[k];v1=(hi[k]-a[k])/d[k]
                t0=max(t0,min(v0,v1));t1=min(t1,max(v0,v1))
                if t1<=t0:
                    good=False;break
        if not good or t1-t0<=2e-10:continue
        # exclude measure-zero contact with a face, edge or vertex
        t=t0+1e-10;stop=t1-1e-10
        ix=np.empty(3,np.int64);step=np.zeros(3,np.int64)
        tm=np.full(3,np.inf);td=np.full(3,np.inf)
        for k in range(3):
            ix[k]=int(np.floor((a[k]+t*d[k]-lo[k])/cell))
            ix[k]=min(dims[k]-1,max(0,ix[k]))
            if d[k]>1e-14:
                step[k]=1;tm[k]=(lo[k]+(ix[k]+1)*cell-a[k])/d[k];td[k]=cell/d[k]
            elif d[k]<-1e-14:
                step[k]=-1;tm[k]=(lo[k]+ix[k]*cell-a[k])/d[k];td[k]=-cell/d[k]
        entered+=1
        while True:
            if ix[0]<0 or ix[0]>=nx or ix[1]<0 or ix[1]>=ny or ix[2]<0 or ix[2]>=nz:break
            counts[ix[0],ix[1],ix[2]]+=1
            bits[ix[0],ix[1],ix[2]]|=np.uint16(1<<line[r])
            tnext=min(tm[0],tm[1],tm[2])
            if tnext>=stop:break
            for k in range(3):
                if abs(tm[k]-tnext)<=1e-11:
                    ix[k]+=step[k];tm[k]+=td[k]
    return counts,bits,entered
def selftest():
    lo=np.zeros(3);n=4;line=np.array([0],np.int64)
    def check(a,b,expected):
        x,m,q=traversal(np.array([a],float),np.array([b],float),line,lo,1.,n,n,n)
        got=set(map(tuple,np.argwhere(x>0)))
        assert got==set(expected),(a,b,got,expected)
        assert int(x.sum())==len(expected) and int(m.sum())==len(expected)
        assert q==int(bool(expected))
    check([-1,.5,.5],[5,.5,.5],[(i,0,0) for i in range(4)])
    check([5,.5,.5],[-1,.5,.5],[(i,0,0) for i in range(4)])
    check([-1,-1,-1],[5,5,5],[(i,i,i) for i in range(4)])
    check([5,5,5],[-1,-1,-1],[(i,i,i) for i in range(4)])
    check([-1,4,.5],[5,4,.5],[])
    check([.2,.5,.5],[1.8,.5,.5],[(0,0,0),(1,0,0)])
    check([-.5,.5,.5],[1.,.5,.5],[(0,0,0)])
    check([-.5,-.5,.5],[0.,0.,.5],[])
    R['dda_selftests']=8
def fractions(mask,state,lc):
    n=int(mask.sum())
    if not n:return {'domain_voxels':0}
    c={k:int((mask&(state==v)).sum()) for k,v in [('hit',1),('sampled_no_hit_ge2',2),('sampled_no_hit_one',3),('unknown',4)]}
    assert sum(c.values())==n
    out={'domain_voxels':n,'counts':c,'fractions':{k:v/n for k,v in c.items()}}
    out['hit_with_ray_evidence']=int((mask&(state==1)&(lc>0)).sum())
    out['connectivity']={}
    for k in (1,2,3):
        m=mask&(state!=1)&(lc>=k)
        count=int(m.sum())
        if count:
            lab,num=label(m,structure=generate_binary_structure(3,1))
            largest=int(np.bincount(lab.ravel())[1:].max())
        else:num=largest=0
        out['connectivity'][str(k)]={'sampled_no_hit_voxels':count,'components':int(num),'largest_voxels':largest,'largest_over_sampled':largest/count if count else None,'largest_over_domain':largest/n}
    return out
def naive(m,hit,lc,lo,hi):
    n=int(m.sum());no=int((m&(hit==0)).sum());unknown=int((m&(hit==0)&(lc==0)).sum())
    return {'z_low':lo,'z_high':hi,'n':n,'no_hit_count':no,'no_hit_fraction':no/n if n else None,'unknown_nohit_count':unknown,'unknown_among_naive_nohit':unknown/no if no else None}
def held_line(domain,height,xyz,lo,bits,hbit,lut,cell):
    # Fixed 10m horizontal blocks (4 x 4), 5m AGL bands (0..6).
    ix=np.floor((xyz[0]-lo[0])/10).astype(np.int64)
    iy=np.floor((xyz[1]-lo[1])/10).astype(np.int64)
    iz=np.floor(np.where(domain,height,0)/5).astype(np.int64)
    block=(ix[:,None,None]*4+iy[None,:,None])*7+iz
    assert np.all((block[domain]>=0)&(block[domain]<112))
    names=['unknown','one_line','two_or_more_lines','train_hit']
    rows=[];matched_ledger=[]
    for i,src in enumerate(SRC_IDS):
        b=np.uint16(1<<i);m=np.uint16(((1<<15)-1)^(1<<i))
        y=(hbit&b)!=0
        observed=domain&(y|((bits&b)!=0))
        train_hit=(hbit&m)!=0
        l=lut[bits&m]
        cat=np.where(train_hit,3,np.minimum(l,2))
        stats={}
        for k,name in enumerate(names):
            u=observed&(cat==k);n=int(u.sum());hits=int((u&y).sum())
            stats[name]={'n':n,'hits':hits,'hit_fraction':hits/n if n else None}
        q={}
        for k in (0,2):
            v=observed&(cat==k)
            n=np.bincount(block[v],minlength=112)
            h=np.bincount(block[v&y],minlength=112)
            q[k]=(n,h)
        use=(q[0][0]>=10)&(q[2][0]>=10)
        ids=np.flatnonzero(use)
        differences=q[0][1][use]/q[0][0][use]-q[2][1][use]/q[2][0][use]
        for idx,gain in zip(ids,differences):
            matched_ledger.append({'source_id':int(src),'block_band':int(idx),'unknown_n':int(q[0][0][idx]),'unknown_hits':int(q[0][1][idx]),'sampled_n':int(q[2][0][idx]),'sampled_hits':int(q[2][1][idx]),'difference':float(gain)})
        rows.append({'source_id':int(src),'observed_n':int(observed.sum()),'states':stats,'matched_strata':len(ids),'mean_matched_difference':float(differences.mean()) if len(ids) else None})
    gains=np.array([x['mean_matched_difference'] for x in rows if x['mean_matched_difference'] is not None],float)
    loo=float(((gains.sum()-gains)/(len(gains)-1)).min()) if len(gains)>1 else None
    screen=len(gains)>=5 and gains.mean()>0 and (gains>0).sum()>len(gains)/2 and loo is not None and loo>0
    pd.DataFrame(matched_ledger).to_csv(OUT/('matched_'+str(cell).replace('.','p')+'.csv'),index=False)
    return {'scored_lines':len(gains),'positive_lines':int((gains>0).sum()),'matched_strata':sum(x['matched_strata'] for x in rows),'mean_matched_hit_fraction_difference':float(gains.mean()) if len(gains) else None,'min_leave_one_line_difference':loo,'positive_screen':bool(screen),'line_results':rows,'scope':'heldout observed voxels only, 1–35m AGL, unknown minus >=2 lines; conditional hit, not true occupancy'}

def main():
    selftest();save()
    p=get('nouragues/313750_446500.laz',50_000_000,'5a1f6288737edfefafda4214e4c6fe31b85af2fa7b250acaa6324c5a128e2190')
    data=[];excluded=0
    with laspy.open(p) as f:
        h=f.header
        assert h.point_count==5930282 and h.global_encoding.value==0
        center=np.floor((h.mins[:2]+h.maxs[:2])/2.)
        xylo=center-20.;xyhi=center+20.
        R['tile_bounds']=[list(map(float,h.mins)),list(map(float,h.maxs))]
        R['center_xy_raw']=center.tolist()
        for a in f.chunk_iterator(500000):
            t=np.asarray(a.gps_time);rn=np.asarray(a.return_number);nr=np.asarray(a.number_of_returns)
            x=np.asarray(a.x);y=np.asarray(a.y);z=np.asarray(a.z)
            keep=(~np.asarray(a.withheld,dtype=bool))&np.isfinite(t)&np.isfinite(x)&np.isfinite(y)&np.isfinite(z)&(rn>=1)&(rn<=nr)&(nr>=1)
            excluded+=int((~keep).sum())
            data.append(np.column_stack((np.asarray(a.point_source_id)[keep],t[keep],rn[keep],nr[keep],x[keep],y[keep],z[keep],np.asarray(a.classification)[keep])))
    a=np.concatenate(data);del data
    assert len(a)+excluded==5930282
    R['excluded_records']=excluded
    R['class_counts']={str(int(k)):int(v) for k,v in zip(*np.unique(a[:,7],return_counts=True))}
    ground=a[(a[:,7]==2)&(a[:,4]>=xylo[0]-10)&(a[:,4]<xyhi[0]+10)&(a[:,5]>=xylo[1]-10)&(a[:,5]<xyhi[1]+10),4:7]
    assert len(ground)>=100
    g=pd.DataFrame(ground,columns=['x','y','z'])
    g['ix']=np.floor(g.x/2).astype(np.int64);g['iy']=np.floor(g.y/2).astype(np.int64)
    gm=g.groupby(['ix','iy'],sort=True)[['x','y','z']].median().to_numpy()
    dtm=LinearNDInterpolator(gm[:,:2],gm[:,2],fill_value=np.nan)
    tree=cKDTree(gm[:,:2])
    zlo=2*np.floor(ground[:,2].min()/2)
    zhi=2*np.ceil((ground[:,2].max()+60)/2)
    lo=np.r_[xylo,zlo];hi=np.r_[xyhi,zhi]
    R['ground_records']=len(ground);R['ground_cells_2m']=len(gm);R['box_raw_m']=[lo.tolist(),hi.tolist()]
    hv_mask=np.isin(a[:,7],[3,4,5])&np.all(a[:,4:7]>=lo,axis=1)&np.all(a[:,4:7]<hi,axis=1)
    hv=a[hv_mask,4:7].copy();hv_sources=a[hv_mask,0].astype(np.int64)
    R['hit_records_excluded_from_line_validation']=int((~np.isin(hv_sources,SRC_IDS)).sum())
    R['vegetation_hit_records_in_box']=len(hv)
    # Identify complete pulse groups, matching frozen synchronization definition.
    a=a[np.lexsort((a[:,2],a[:,1],a[:,0]))]
    same=(a[1:,0]==a[:-1,0])&(a[1:,1]==a[:-1,1])
    st=np.r_[0,np.flatnonzero(~same)+1];en=np.r_[st[1:],len(a)];size=en-st
    bad=np.r_[False,same&((a[1:,2]!=a[:-1,2]+1)|(a[1:,3]!=a[:-1,3]))]
    comp=(size==a[st,3])&(a[st,2]==1)&(a[en-1,2]==size)&(np.add.reduceat(bad.astype(np.int8),st)==0)
    R['pulse_inventory']={'groups':len(st),'complete':int(comp.sum()),'incomplete':int((~comp).sum())}
    first=a[st[comp&np.isin(a[st,0],SRC_IDS)],:7].copy()
    del a,st,en,size,bad,comp,same
    assert len(first)>1000
    t=first[:,1]
    tr=get('Trajectos_Nouragues_2019.txt',400_000_000,'63516879a8ccc753383926bfe1397cc3b70c796afa003cb203f64a689605d419')
    parts=[];prev=None;num=0
    wanted=['Time[s]','Easting[m]','Northing[m]','Height[m]','Roll[deg]','Pitch[deg]','Yaw[deg]']
    for df in pd.read_csv(tr,sep=r'\s+',chunksize=250000):
        assert list(df.columns)==wanted
        b=df.to_numpy(float);assert np.isfinite(b).all() and (np.diff(b[:,0])>0).all()
        if prev is not None:assert b[0,0]>prev
        prev=b[-1,0];num+=len(b)
        keep=(b[:,0]>=t.min()-2)&(b[:,0]<=t.max()+2)
        if keep.any():parts.append(b[keep,:4])
    assert num==3769053
    b=np.concatenate(parts)
    ix=np.searchsorted(b[:,0],t,side='right')-1
    ok=(ix>=0)&(ix<len(b)-1);ix=np.clip(ix,0,len(b)-2)
    gap=b[ix+1,0]-b[ix,0];ok&=gap<=.02
    w=(t-b[ix,0])/gap
    origin=b[ix,1:4]+w[:,None]*(b[ix+1,1:4]-b[ix,1:4])
    d=first[:,4:7]-origin;dist=np.linalg.norm(d,axis=1)
    ok&=(d[:,2]<0)&(dist>=50)&(dist<=2000)
    R['eligible_complete_first_rays']=len(first);R['valid_first_rays']=int(ok.sum());R['valid_fraction']=float(ok.mean())
    assert ok.mean()>=.99
    dest=first[ok,4:7]-.25*d[ok]/dist[ok,None]
    origin=origin[ok]
    line=np.searchsorted(SRC_IDS,first[ok,0]).astype(np.int64)
    assert (line>=0).all() and (line<15).all()
    del first,d,dist,t,ix,w,b,parts
    lut=np.array([i.bit_count() for i in range(1<<15)],np.uint8)
    for cell in (1.,.5,2.):
        dims=np.rint((hi-lo)/cell).astype(np.int64)
        assert np.allclose(dims*cell,hi-lo)
        nx,ny,nz=map(int,dims)
        xyz=[lo[k]+(np.arange(dims[k])+.5)*cell for k in range(3)]
        xx,yy=np.meshgrid(xyz[0],xyz[1],indexing='ij')
        query=np.column_stack((xx.ravel(),yy.ravel()))
        zz=np.asarray(dtm(query),float);near=tree.query(query,k=1)[0]
        zz=np.where(near<=5,zz,np.nan).reshape(nx,ny)
        sup=float(np.isfinite(zz).mean());assert sup>=.8
        height=xyz[2][None,None,:]-zz[:,:,None]
        domain=np.isfinite(height)&(height>=1)&(height<60)
        hit=np.zeros(tuple(dims),np.uint32)
        iv=np.floor((hv-lo)/cell).astype(np.int64)
        good=np.all((iv>=0)&(iv<dims),axis=1);iv=iv[good]
        np.add.at(hit,tuple(iv.T),1)
        assert int(hit.sum())==len(iv)
        hs=hv_sources[good];known=np.isin(hs,SRC_IDS)
        hbit=np.zeros(tuple(dims),np.uint16)
        flags=(1<<np.searchsorted(SRC_IDS,hs[known])).astype(np.uint16)
        np.bitwise_or.at(hbit,tuple(iv[known].T),flags)
        rc,bits,entered=traversal(np.ascontiguousarray(origin),np.ascontiguousarray(dest),line,lo,cell,nx,ny,nz)
        lc=lut[bits]
        assert np.array_equal(rc>0,lc>0)
        state=np.zeros(tuple(dims),np.uint8)
        state[domain&(hit>0)]=1
        state[domain&(hit==0)&(lc>=2)]=2
        state[domain&(hit==0)&(lc==1)]=3
        state[domain&(hit==0)&(lc==0)]=4
        assert np.array_equal(domain,state>0)
        s={'voxel_size_m':cell,'dimensions':dims.tolist(),'horizontal_dtm_support':sup,'unsupported_horizontal_centres':int((~np.isfinite(zz)).sum()),'intersecting_first_rays':int(entered),'all_domain':fractions(domain,state,lc),'bands':[]}
        for j in range(0,60,5):
            m=domain&(height>=j)&(height<j+5)
            s['bands'].append({'z_low':j,'z_high':j+5,**fractions(m,state,lc)})
        old=Path('prior')/('voxel_'+str(cell).replace('.','p')+'.npz')
        receipt=json.loads(Path('prior/receipt.json').read_text())
        assert receipt['status']=='OBSERVED_RAY_VOXEL_PILOT_COMPLETE'
        assert sha(old)==receipt['resolutions'][str(cell)]['artifact_sha256']
        with np.load(old,allow_pickle=False) as p0:
            for name,new in [('state',state),('vegetation_hit_count',hit),('ray_count',rc),('source_id_mask',bits),('source_ids',SRC_IDS),('origin',lo)]:
                assert np.array_equal(p0[name],new,equal_nan=True),name
            z0=p0['dtm'];mask=np.isfinite(zz)
            assert np.array_equal(np.isfinite(z0),mask),'dtm finite support'
            max_delta=float(np.max(np.abs(z0[mask]-zz[mask]))) if mask.any() else 0.
            R['replay_dtm_max_abs_diff_m_'+str(cell)]=max_delta
            assert max_delta<=1e-8,('DTM non-roundoff disagreement',max_delta)
        s['independent_artifact_replay']='HASH_AND_DISCRETE_ARRAYS_EXACT_DTM_WITHIN_1E-8_M'
        s['naive_nohit_diagnostic']=[naive(m,hit,lc,z0,z1) for z0,z1,m in [(1,35,domain&(height<35)),(1,60,domain)]+[(j,j+5,domain&(height>=j)&(height<j+5)) for j in range(0,60,5)]]
        canopy=domain&(height<35)
        s['within_canopy']=fractions(canopy,state,lc)
        s['held_line']=held_line(canopy,height,xyz,lo,bits,hbit,lut,cell)
        s['artifact_sha256']=sha(old)
        R['resolutions'][str(cell)]=s;save()
    p.unlink();tr.unlink()
    R['status']='HELD_LINE_VALIDATION_COMPLETE';save()
try:main()
except Exception as e:R.update(status='SOURCE_OR_QC_STOP',error_type=type(e).__name__,error=str(e)[:350]);save();raise
