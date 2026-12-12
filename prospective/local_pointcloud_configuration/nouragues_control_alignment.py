"""Terrain-only independent registration diagnostic, no biological fit."""
from pathlib import Path
import json, hashlib, re
import numpy as np
import pandas as pd
import geopandas as gpd
import requests,laspy
from pyproj import Transformer,CRS
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
OUT=Path('control_alignment_output');OUT.mkdir(exist_ok=True)
R={'status':'START','limits':['Two survey networks rooted in dGPS origins, not 986 independent GPS fixes.','Vertical datum and marker heights may differ; median offsets estimated in training blocks.','Relative terrain registration is not authoritative CRS metadata or exact tower location.'],'tiles':[],'plots':{}}
def save():
    (OUT/'receipt.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
    print('CONTROL_ALIGN '+json.dumps(R,allow_nan=False),flush=True)
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def source_file(name):
    a=list(Path('control').rglob(name));assert len(a)==1,(name,len(a));return a[0]
T={k:Transformer.from_crs(4326,k,always_xy=True,allow_ballpark=False) for k in (2972,2971)}
try:
    refs=[]
    for label,name in [('mainland','RefPoints.shp'),('island','I_RefPoints.shp')]:
        f=gpd.read_file(source_file(name));assert f.crs.to_epsg()==4326
        assert len(f)==(529 if label=='mainland' else 457) and f.geometry.geom_type.eq('Point').all()
        z=pd.to_numeric(f.Z,errors='coerce').to_numpy(float);assert np.isfinite(z).all() and np.ptp(z)>2
        d=pd.DataFrame({'plot':label,'row':np.arange(len(f)),'z_ref':z,'lon':f.geometry.x,'lat':f.geometry.y})
        for k,t in T.items():d['x'+str(k)],d['y'+str(k)]=t.transform(d.lon.to_numpy(),d.lat.to_numpy())
        refs.append(d)
        R['plots'][label]={'n':len(d),'z_ref_range':list(map(float,[z.min(),z.max()])), 'z_ref_sd':float(z.std())}
    d=pd.concat(refs,ignore_index=True)
    R['transform_accuracy_m']={str(k):t.accuracy for k,t in T.items()}
    names=['Structures.shp','I_Structures.shp','Trails.shp','I_Trails.shp']
    R['explicit_tower_mentions']=[]
    for name in names:
        f=gpd.read_file(source_file(name));cols=[x for x in f.columns if x.lower() in ('type_','name','notes','details','type')]
        for i,row in f.iterrows():
            v=' | '.join(str(row[x]) for x in cols)
            if re.search(r'copas|tower|pylon|pylône|pylone|tour rouge|tour verte|mast',v,re.I):
                p=row.geometry.centroid
                R['explicit_tower_mentions'].append({'layer':name,'row':int(i),'text':v[:300],'lon':float(p.x),'lat':float(p.y),'geometry_type':row.geometry.geom_type})
    headers=json.loads(Path('headers/headers.json').read_text())
    assert len(headers)==495 and all(h['status']=='OK' for h in headers)
    centers=np.vstack([d[['x'+str(k),'y'+str(k)]].to_numpy() for k in T])
    hits=[h for h in headers if np.any((centers[:,0]>=h['xmin']-12)&(centers[:,0]<=h['xmax']+12)&(centers[:,1]>=h['ymin']-12)&(centers[:,1]<=h['ymax']+12))]
    assert 0<len(hits)<=25, len(hits)
    R['selected_tiles']=len(hits);save()
    parts=[];total=0
    for i,h in enumerate(hits):
        p=OUT/'temp.laz';size=0
        assert h['url'].startswith('https://dap.ceda.ac.uk/neodc/forestscan/data/french_guiana/nourages/ALS-Nouragues-2019-PerPlot/')
        with requests.get(h['url'],stream=True,timeout=(30,90)) as q:
            q.raise_for_status()
            with p.open('wb') as f:
                for b in q.iter_content(1024*1024):
                    size+=len(b)
                    if size>120_000_000 or total+size>1_200_000_000:raise ValueError('byte cap')
                    f.write(b)
        total+=size
        with p.open('rb') as f:assert hashlib.sha256(f.read(375)).hexdigest()==h['sha256_header']
        with laspy.open(p) as f:
            assert f.header.point_count==h['point_count'] and f.header.parse_crs().to_2d().equals(CRS.from_epsg(2971),ignore_axis_order=True)
            for a in f.chunk_iterator(500000):
                m=(np.asarray(a.classification)==2)&~np.asarray(a.withheld,dtype=bool)
                if m.any():parts.append(np.column_stack([np.asarray(a.x)[m],np.asarray(a.y)[m],np.asarray(a.z)[m]]))
        R['tiles'].append({'name':h['url'].split('/')[-1],'bytes':size,'sha256':sha(p)})
        p.unlink()
    R['downloaded_bytes']=total
    p=np.unique(np.concatenate(parts),axis=0)
    R['unique_ground_returns']=len(p)
    # Common global projected origin ensures the TIN is identical across hypotheses.
    origin=p[:,:2].min(0)
    xy=p[:,:2]-origin
    q=pd.DataFrame({'ix':np.floor(xy[:,0]/2).astype(int),'iy':np.floor(xy[:,1]/2).astype(int),'x':xy[:,0],'y':xy[:,1],'z':p[:,2]})
    a=q.groupby(['ix','iy'],sort=True)[['x','y','z']].median().to_numpy()
    R['ground_cells']=len(a)
    tree=cKDTree(a[:,:2]);tin=LinearNDInterpolator(a[:,:2],a[:,2],fill_value=np.nan)
    for k in T:
        xy=d[['x'+str(k),'y'+str(k)]].to_numpy()-origin
        z=np.asarray(tin(xy),float);n=tree.query(xy,k=1)[0]
        d['z'+str(k)]=np.where(n<=5,z,np.nan);d['nearest'+str(k)]=n
    d['paired']=d[['z2971','z2972']].notna().all(axis=1)
    d['block']=(np.floor(d.x2972/50).astype(int).astype(str)+'_'+np.floor(d.y2972/50).astype(int).astype(str))
    d.to_csv(OUT/'control_ground_join.csv',index=False)
    winners=[]
    for label,full in d.groupby('plot',sort=True):
        q=full[full.paired].copy()
        s=R['plots'][label]
        s.update(paired_n=len(q),support_by_crs={str(k):int(full['z'+str(k)].notna().sum()) for k in T},blocks=int(q.block.nunique()))
        if len(q)<50 or q.block.nunique()<4:s['status']='SUPPORT_STOP';continue
        rows=[]
        for b,x in q.groupby('block',sort=True):
            train=q[q.block!=b]
            rec={'block':b,'n':len(x)}
            for k in T:
                offset=float(np.median(train['z'+str(k)]-train.z_ref))
                err=x['z'+str(k)]-x.z_ref-offset
                rec['offset'+str(k)]=offset
                rec['mae'+str(k)]=float(np.mean(np.abs(err)))
                rec['mse'+str(k)]=float(np.mean(err**2))
            rows.append(rec)
        v=pd.DataFrame(rows)
        s['block_results']=rows
        scores={str(k):{'mae':float(v['mae'+str(k)].mean()),'rmse':float(np.sqrt(v['mse'+str(k)].mean())),'spearman':float(spearmanr(q.z_ref,q['z'+str(k)]).statistic)} for k in T}
        s['scores']=scores
        winner=min(scores,key=lambda k:scores[k]['mae']);other='2971' if winner=='2972' else '2972'
        gain=v['mae'+other]-v['mae'+winner]
        improvement=float(gain.mean()/scores[other]['mae'])
        deletion=float((gain.sum()-gain).min()/(len(gain)-1))
        s.update(winner=winner,relative_mae_improvement=improvement,min_delete_block_gain=deletion,positive_blocks=int((gain>0).sum()),status='SCORED')
        if improvement>=.2 and deletion>0:winners.append(winner)
    R['decision']='TERRAIN_PREFERS_'+winners[0] if len(winners)==2 and len(set(winners))==1 else 'KEEP_BOTH_CRS_HYPOTHESES'
    R['status']='CONTROL_ALIGNMENT_COMPLETE';save()
except Exception as e:R.update(status='SOURCE_OR_QC_STOP',error=type(e).__name__+': '+str(e)[:350]);save();raise
