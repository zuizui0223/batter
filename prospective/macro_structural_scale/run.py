"""V12: within-range environmental variance at nested spatial scales."""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
AXES=['height','pavd','bio1','bio4','bio5','bio6','bio12','bio15','cover','logpai','abslat']
ORIGINS=[(0,0),(4,0),(0,4),(4,4)]
SCALES=[8,16,32,64]
CONTRASTS=[('height','climate'),('height','quantity'),('pavd','climate'),('pavd','quantity')]
SOURCES={
 'macro_membership.zip':('7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7','macro_fd_v51b_membership.npz','8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e'),
 'macro_native_environment_cache.zip':('843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7','native_environment_cache.npz','6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf'),
 'macro_availability.zip':('d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1','macro_fd_v51b_availability.npz','885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f'),
 'macro_v55b.zip':('f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b','macro_fd_v55b_predictions.csv','f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf')}

def sha(b):return hashlib.sha256(b).hexdigest()
def load(root):
    data={}
    for f,(zh,m,mh) in SOURCES.items():
        b=(root/f).read_bytes();assert sha(b)==zh,f
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert z.testzip() is None
            v=z.read(m);assert sha(v)==mh,m
        if m.endswith('.npz'):
            with np.load(io.BytesIO(v),allow_pickle=False) as a:data[f]={k:a[k].copy() for k in a.files}
        else:data[f]=pd.read_csv(io.BytesIO(v))
    M,E,A,D=[data[f] for f in SOURCES]
    assert all(np.array_equal(E[k],A[k]) for k in ['row','col','region','regions'])
    gh=sha(np.c_[A['row'],A['col'],A['region']].astype('<i4').tobytes())
    assert gh==str(M['grid_sha256'])=='863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f'
    assert E['values'].shape==(167361,11) and np.isfinite(E['values']).all()
    assert set(np.unique(M['guard24']))==set(np.unique(M['guard12']))=={-1,0,1}
    D=D[(D.design=='primary24')&(D.cohort=='full')].sort_values(['region','genus','species']).reset_index(drop=True)
    assert len(D)==145 and D.species.nunique()==122 and D.region.nunique()==6 and not D.duplicated(['species','region']).any()
    return M,E,D

def partition(x,r,c,g,shift,filter_singletons=False,conditional=False):
    assert c.min()>=0 and c.max()<10000
    pairs=((r+shift[0])//g)*10000+(c+shift[1])//g
    _,idx,ct=np.unique(pairs,return_inverse=True,return_counts=True)
    if filter_singletons:
        keep=ct[idx]>1
        x=x[keep];idx=idx[keep];ct=np.bincount(idx,minlength=len(ct))
    assert len(x)>1
    xc=x-x.mean(0)
    total=np.einsum('ij,ij->j',xc,xc)
    assert np.all(total>1e-12),'nonpositive total SSE'
    sums=np.stack([np.bincount(idx,weights=xc[:,i],minlength=len(ct)) for i in range(xc.shape[1])],axis=1)
    mu=sums/np.maximum(ct[:,None],1)
    d=xc-mu[idx]
    within=np.einsum('ij,ij->j',d,d)
    between=np.einsum('i,ij,ij->j',ct,mu,mu)
    err=float(np.max(np.abs(within+between-total)/total))
    assert err<1e-10 and np.all(within>=0) and np.all(within<=total*(1+1e-10))
    f=within/total
    row={k:float(v) for k,v in zip(AXES,f)}
    row.update(climate=float(f[2:8].mean()),quantity=float(f[8:10].mean()),cells=len(x),tiles=int((ct>0).sum()),singleton_tiles=int((ct==1).sum()),singleton_cell_fraction=float((ct==1).sum()/len(x)),identity_relerr=err)
    if conditional:
        assert within[1]>1e-12
        predictors=np.delete(d,1,axis=1)
        scale=np.sqrt(np.einsum('ij,ij->j',predictors,predictors));keep=scale>1e-12
        z=predictors[:,keep]/scale[keep]
        beta,_,rank,_=np.linalg.lstsq(z,d[:,1],rcond=None)
        resid=d[:,1]-z@beta
        row['pavd_local_residual_fraction']=float((resid@resid)/within[1]);row['projection_rank']=int(rank)
    return row

def summary(d):
    fields=AXES+['climate','quantity']
    if 'pavd_local_residual_fraction' in d and d.pavd_local_residual_fraction.notna().all():fields+=['pavd_local_residual_fraction']
    g=d.groupby(['region','genus'])[fields].mean()
    rr=g.groupby(level=0).mean();p=rr.mean()
    cv=lambda a:{f'{x}_minus_{y}':float(a[x]-a[y]) for x,y in CONTRASTS}
    out={'species_region_rows':len(d),'species':d.species.nunique(),'genera':d.genus.nunique(),'regional_genus_units':len(g),'regions':len(rr),'mean':p.to_dict(),'contrasts':cv(p),'region_means':{r:v.to_dict() for r,v in rr.iterrows()},'region_contrasts':{r:cv(v) for r,v in rr.iterrows()},'omit_one_region':{r:cv(rr.drop(r).mean()) for r in rr.index}}
    rng=np.random.default_rng(20261202);boot=[]
    for r,v in g.groupby(level=0):
        a=v.to_numpy();k=rng.integers(0,len(a),size=(9999,len(a)));boot.append(a[k].mean(1))
    b=np.mean(boot,axis=0)
    out['conditional_genus_reference_95']={f'{x}_minus_{y}':np.quantile(b[:,fields.index(x)]-b[:,fields.index(y)],[.025,.975]).tolist() for x,y in CONTRASTS}
    return out

def main(root,out):
    out.mkdir(parents=True,exist_ok=True);M,E,D=load(root);V=E['values'];r=E['row'];c=E['col'];reg=E['region'];rs=E['regions'].tolist();mi={s:i for i,s in enumerate(M['names'])}
    rows=[];reference=[];maxerr=0.;count_total={}
    for tag,guard,non_single in [('primary','guard24',False),('guard12','guard12',False),('non_singleton96','guard24',True)]:
        ct=0
        for q in D.itertuples():
            mask=(M[guard][mi[q.species]]==1)&(reg==rs.index(q.region));x=V[mask];rr=r[mask];cc=c[mask];ct+=len(x)
            if guard=='guard24':
                assert len(x)==q.inside_cells
                err=np.max(np.abs(x[:,:2].mean(0)-[q.raw_focal_log1p_RH98,q.raw_focal_bottom_half_PAVD]));maxerr=max(maxerr,float(err));assert err<1e-12
            for g in ([8] if non_single else SCALES):
                for shift in ORIGINS:
                    v=partition(x,rr,cc,g,shift,non_single,conditional=g==8)
                    rows.append({'design':tag,'species':q.species,'genus':q.genus,'family':q.family,'region':q.region,'scale_km':g*12,'shift_r':shift[0],'shift_c':shift[1],**v})
        count_total[tag]=ct
        print(tag,ct,flush=True)
    for k,region in enumerate(rs):
        mask=reg==k
        for g in SCALES:
            for shift in ORIGINS:
                v=partition(V[mask],r[mask],c[mask],g,shift,False,conditional=g==8)
                reference.append({'region':region,'scale_km':g*12,'shift_r':shift[0],'shift_c':shift[1],**v})
    df=pd.DataFrame(rows);ref=pd.DataFrame(reference)
    df.to_csv(out/'origin_partitions.csv.gz',index=False,compression={'method':'gzip','mtime':0});ref.to_csv(out/'region_reference.csv',index=False)
    keys=['design','species','genus','family','region','scale_km']
    averaged=df.groupby(keys,as_index=False).mean(numeric_only=True).drop(columns=['shift_r','shift_c'])
    averaged.to_csv(out/'species_scale.csv',index=False)
    summaries={}
    for (tag,scale),g in averaged.groupby(['design','scale_km']):
        s=summary(g);s['tile_support']={k:{'median':float(g[k].median()),'min':float(g[k].min()),'max':float(g[k].max())} for k in ['cells','tiles','singleton_cell_fraction']};summaries[f'{tag}_{scale}']=s
    max_drop=0.
    for _,g in df[df.design!='non_singleton96'].groupby(['design','species','region','shift_r','shift_c']):
        f=g.sort_values('scale_km')[AXES].to_numpy();max_drop=min(max_drop,float(np.diff(f,axis=0).min()))
    assert max_drop>-1e-10
    rmean=ref.groupby(['region','scale_km'])[AXES+['climate','quantity']].mean().groupby('scale_km').mean()
    receipt={'status':'COMPLETE','design_commit':'14a71ad6f706b684a8406a3fdfa7e6b32b2295dc','sources':SOURCES,'grid_cells':len(V),'species_region_rows':len(D),'species':D.species.nunique(),'regions':rs,'cell_instances':count_total,'max_original_mean_error':maxerr,'max_sse_identity_relative_error':float(df.identity_relerr.max()),'min_nested_increment':max_drop,'summaries':summaries,'regional_full_forest_reference':{str(k):v.to_dict() for k,v in rmean.iterrows()},'limitations':['Finite mapped forest-cell population, not actual use or flight heights.','Native 12km aggregated GEDI metrics, not 3D free-space volume.','Overlapping species ranges and taxonomic sampling are not independent replicates.','Climate and GEDI source resolution and noise differ.','Conditional genus bootstrap varies roster weights, not observation uncertainty.']}
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2,allow_nan=False,default=lambda a:a.item() if isinstance(a,np.generic) else str(a))+'\n')
    print(json.dumps({k:{'mean':{x:round(s['mean'][x],5) for x in ['height','pavd','climate','quantity']},'contrast':s['contrasts'],'reference':s['conditional_genus_reference_95']} for k,s in summaries.items()},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,default=Path('/mnt/data'));p.add_argument('--out',type=Path,default=Path('/mnt/data/macro_scale_v12/results'));a=p.parse_args();main(a.inputs,a.out)
