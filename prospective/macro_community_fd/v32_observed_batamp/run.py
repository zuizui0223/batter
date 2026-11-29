"""Evaluate frozen V32 North American A/T on a separately reported monitoring archive."""
import collections
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import zipfile

import numpy as np
import pandas as pd
from pyproj import Transformer
import requests

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE))
import macro_fd_v32_regional_pool_transfer as v32
from macro_fd_v15_batamp_admission import PIN, FILES, verify, dictionary, numbers
from macro_fd_v4_global_ranges import read_ranges, wing, REGIONS
from macro_fd_v7_multidomain import mapping
from combine_v6b_coverage import acquire


def climate(out, transform, shape):
    path = Path('na_reference/prospective/macro_community_fd/macro_fd_v5_structure.py')
    spec = importlib.util.spec_from_file_location("pinned_climate", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    expected = json.loads((BASE/"MACRO_FD_V17_BATAMP_SORTING_RESULT.json").read_text())["climate"]
    prefix = "https://raw.githubusercontent.com/tanyalama/project_canada_lynx_wgs/53b2fbfbda6b886080a4518ee92186a069d91ed0/lfmm/current_wc2.1_10m_bio/"
    with tempfile.TemporaryDirectory() as tmp:
        archive = Path(tmp)/"climate.zip"
        with zipfile.ZipFile(archive,"w") as bundle:
            for name, sha in expected["members"].items():
                response=requests.get(prefix+name,timeout=(15,90))
                response.raise_for_status()
                assert hashlib.sha256(response.content).hexdigest()==sha
                bundle.writestr(name,response.content)
        values,coverage=module.climate(out,*module.edges(transform,shape),archive=archive)
    for k in ("members","native_shape","common_valid_pixels","range_cells_ge50pct"):
        assert out['climate'][k] == expected[k]
    return values, coverage


def maps(out):
    names,R,shape,crs,T=read_ranges(out)
    w=wing(out); reported,sources,_=acquire(out)
    broad=mapping(reported,sources,names,w,out).sort_index()
    tab=broad.loc[broad.index.intersection(w.index)].sort_index();assert len(tab)==234
    rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
    lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
    reg=np.full(len(rc),"other",dtype="U24")
    for label,(l,h,bot,top) in REGIONS.items():
        mask=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[mask]=="other");reg[mask]=label
    clim,cc=climate(out,T,shape)
    P, keep, info = v32.select(R,names,tab,reg,rc,clim,cc,.2)
    assert info["cells"]==7264 and info["regions"]["North_America"]["cells"]==1297
    z,scale=v32.encode(tab,w,True); J=z[:,:12]*scale
    target=reg[keep]=="North_America"; native=np.flatnonzero(keep)[target]
    roster={cell:np.flatnonzero(row>0) for cell,row in zip(native,P[target])}
    meta=json.loads((BASE/'MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json').read_text())
    target_rc=rc[keep][target]; predicted={}
    for grain in [5,10]:
        ids=v32.block_ids(rc[keep]//grain)
        train=(~target)&~np.isin(ids,ids[target]); assert not set(ids[train])&set(ids[target])
        pc,_=v32.analog(clim[keep],P,reg[keep],ids,train,target); c=pc@J
        keys=sorted(set(map(tuple,target_rc//grain)),key=v32.keyhash)
        lut={k:i%5 for i,k in enumerate(keys)}
        fold=np.array([lut[tuple(key)] for key in target_rc//grain])
        A=np.empty_like(c);TT=np.empty_like(c); ti=np.flatnonzero(target)
        for k in range(5):
            cal=fold==(k+1)%5; test=fold==k
            ix=np.zeros(len(P),bool); ix[ti[cal]]=True
            wc=v32.weights(reg[keep],ids,ix)[ix]
            t=(wc@P[ti[cal]])@J
            TT[test]=t
            A[test]=v32.project(c[test]+t-wc@c[cal])
        actual=P[target]@J; wt=v32.weights(reg[keep],ids,target)[target]
        replays={}
        for mode,arr in [('A',A),('T',TT)]:
            mse=float(wt@(((arr-actual)/scale)**2).sum(axis=1))
            check=meta['cohorts']['primary']['tests']['climate'][str(grain)]['regions']['North_America']['MSE'][mode][2]
            assert abs(mse-check)<1e-9,(mode,mse,check)
            replays[mode]=mse
        predicted[grain]={'A':A,'T':TT,'map':actual,'fold':fold,'block':ids[target]}
        out.setdefault('replay',{})[grain]=replays
    return tab.index,J,scale,native,roster,shape,crs,T,predicted


def survey(out, names,J,native,roster,shape,crs,T):
    root=Path('batamp'); out['BatAMP']={p:verify(root,PIN,p,v) for p,v in FILES.items()}
    verify(root,PIN,'ui/src/config.js')
    names_by_code=dictionary((root/'ui/src/config.js').read_text())
    d=pd.read_feather(root/'ui/static/data/detectors.feather')
    s=pd.read_feather(root/'ui/static/data/spp_detections.feather')
    numbers(d,["id","siteId","lat","lon"])
    numbers(s,["detId","year","month","species","detections","detectionNights","detectorNights"])
    assert len(d)==9485 and len(s)==262107 and d.id.is_unique and not s.duplicated(['detId','year','month','species']).any()
    assert np.all((s.detections>0)==(s.detectionNights>0))
    for k in ('dataset','source','countType'): d[k]=d[k].astype(object).fillna('').astype(str).str.strip()
    d=d.loc[d.siteId.notna()&d.dataset.ne('')&d.source.isin(['batamp','nabat'])&d.countType.isin(['a','p'])&d.lon.between(-170,-50)&d.lat.between(15,70)].copy()
    x,y=Transformer.from_crs(4326,crs,always_xy=True).transform(d.lon.to_numpy(),d.lat.to_numpy())
    col,row=(~T)*(x,y)
    d['cell']=np.floor(row).astype(int)*shape[1]+np.floor(col).astype(int)
    interior=(np.minimum(col%1,1-col%1)*T.a>=15000)&(np.minimum(row%1,1-row%1)*abs(T.e)>=15000)
    d=d.loc[interior&d.cell.isin(native)]
    spi={v:i for i,v in enumerate(names)}
    s['sp']=s.species.map(names_by_code).map(spi)
    s=s.loc[s.sp.notna()&s.year.between(2019,2022)&s.month.between(5,9)&s.detectorNights.ge(5)].copy()
    s['sp']=s.sp.astype(int); s=s.merge(d[['id','siteId','cell','source','countType']],left_on='detId',right_on='id',validate='many_to_one')
    rec=[]
    for key,g in s.groupby(['detId','year','month','detectorNights'],observed=True):
        assert g.sp.is_unique
        menu=g.sp.to_numpy(); seen=g.loc[g.detections.gt(0),'sp'].to_numpy(); d0=g.iloc[0]; cell=int(d0.cell)
        rec.append(dict(detId=int(key[0]),year=int(key[1]),month=int(key[2]),nights=int(key[3]),site=int(d0.siteId),source=d0.source,ctype=d0.countType,cell=cell,n=len(menu),menu=menu,seen=seen,coverage=len(np.intersect1d(menu,roster[cell]))/len(roster[cell])))
    u=pd.DataFrame(rec).sort_values(['n','nights','detId'],ascending=[False,False,True],kind='stable').drop_duplicates(['detId','year','month']).drop_duplicates(['site','source','ctype','year','month'])
    def counts(frame):
        return {'units':len(frame),'sites':int(frame.site.nunique()),'cells':int(frame.cell.nunique())}
    out['flow']={'on_map':counts(u)}; u=u[u.n>=5].copy();out['flow']['five_monitored']=counts(u)
    out['pool_coverage_quantiles']=np.quantile(u.coverage,[0,.25,.5,.75,1]).tolist() if len(u) else []
    u=u[u.coverage>=.8].copy();out['flow']['at_least_80pct']=counts(u)
    out['empty_units']=int(sum(len(row)==0 for row in u.seen))
    u=u[u.seen.map(len)>0].copy(); out['flow']['nonempty']=counts(u)
    species=np.unique(np.concatenate(list(u.seen))) if len(u) else np.array([],int)
    menus=np.unique(np.concatenate(list(u.menu))) if len(u) else np.array([],int)
    out['detected_species']=int(len(species));out['monitored_species']=int(len(menus))
    out['detected_profiles']=int(len(np.unique(J[species],axis=0)))
    out['monitored_profiles']=int(len(np.unique(J[menus],axis=0)))
    return u


def main():
    out={'status':'START'}
    names,J,scale,native,roster,shape,crs,T,pred=maps(out)
    u=survey(out,names,J,native,roster,shape,crs,T)
    rows=[]
    for (cell,site),g in u.groupby(['cell','site']):
        rows.append((cell,site,np.mean([J[x].mean(0) for x in g.seen],axis=0),np.mean([J[x].mean(0) for x in g.menu],axis=0)))
    grouped=collections.defaultdict(list)
    for cell,site,obs,menu in rows: grouped[cell].append([obs,menu])
    cellids=sorted(grouped); count=len(cellids)
    obs=np.array([np.mean(grouped[c],axis=0) for c in cellids]).reshape(count,2,12)
    ix=pd.Index(native).get_indexer(cellids);assert np.all(ix>=0)
    profile_count=collections.Counter(map(tuple,np.round(obs[:,0,:],8))); differing=count-max(profile_count.values(),default=0)
    out['cells_differing_from_modal_profile']=differing
    gates={'units':len(u)>=100,'cells':count>=20,'detected_profiles':out['detected_profiles']>=2,'different_cells':differing>=10}
    for grain,p in pred.items():
        byfold=np.bincount(p['fold'][ix],minlength=5).tolist(); nblocks=len(np.unique(p['block'][ix]))
        out.setdefault('geographic_support',{})[grain]={'blocks':nblocks,'fold_cells':byfold}
        gates['blocks_'+str(grain)]=nblocks>=(10 if grain==5 else 5);gates['folds_'+str(grain)]=min(byfold)>=2
    out['gates']=gates
    if all(gates.values()):
        out['status']='SCORED'
        for grain,p in pred.items():
            b=p['block'][ix];ans={}
            for name,y0 in [('observed',obs[:,0,:]),('monitored_menu',obs[:,1,:]),('mapped',p['map'][ix])]:
                losses={k:(((p[k][ix]-y0)/scale)**2).sum(1) for k in ('A','T')}
                scores={k:pd.Series(e).groupby(b).mean().to_numpy() for k,e in losses.items()}
                gain=scores['T']-scores['A']
                ans[name]={'MSE':{k:float(x.mean()) for k,x in scores.items()},'gain':float(gain.mean()),'improving_blocks':int(sum(gain>0)),'min_omit_one':float(((gain.sum()-gain)/(len(gain)-1)).min())}
            out.setdefault('scores',{})[grain]=ans
    else: out['status']='OBSERVATION_SUPPORT_STOP'
    print(out['status'],out['flow'],out['gates'])
    Path('observed_result.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    main()
