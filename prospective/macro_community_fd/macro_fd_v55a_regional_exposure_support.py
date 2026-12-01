"""V55A: regional mapped forest exposure support only (no environmental values)."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile
import numpy as np

CONTRACT = '8c200ef955d786a94ffcf08631e8148b991a3dc5'
POLYGON_ZIP = '7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7'
MEMBERSHIP = '8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e'
POLYGON_JSON = 'c7f22c05567890f6a406355b19eff2beaa8f7a1503b95749d76bc7db075d536b'
ENV_ZIP = 'd08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1'
MASK = '885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f'
GRID = '863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f'

def sha(b):
    return hashlib.sha256(b).hexdigest()

def load_archive(path, expected):
    b=Path(path).read_bytes(); assert sha(b)==expected
    z=zipfile.ZipFile(io.BytesIO(b)); assert z.testzip() is None
    return z

def admission(polygon, environment):
    with load_archive(polygon, POLYGON_ZIP) as z:
        b=z.read('macro_fd_v51b_support_result.json'); assert sha(b)==POLYGON_JSON
        j=json.loads(b); assert j['status']=='V51B_FROZEN_SUPPORT_STOP'
        b=z.read('macro_fd_v51b_membership.npz'); assert sha(b)==MEMBERSHIP
        with np.load(io.BytesIO(b),allow_pickle=False) as a:
            names, m24, m12, areas, grid=[a[k].copy() for k in ('names','guard24','guard12','global_area_km2','grid_sha256')]
    with load_archive(environment,ENV_ZIP) as z:
        b=z.read('macro_fd_v51b_availability.npz'); assert sha(b)==MASK
        with np.load(io.BytesIO(b),allow_pickle=False) as a:
            row,col,rid,regions=[a[k].copy() for k in ('row','col','region','regions')]
    assert len(names)==len(set(names))==160 and list(names)==j['roster']['names']
    assert str(grid)==GRID and sha(np.c_[row,col,rid].astype('<i4').tobytes())==GRID
    assert len(row)==167361 and m24.shape==m12.shape==(160,len(row))
    assert sha(m24.tobytes())==j['outputs']['membership24_canonical_sha256'] and sha(m12.tobytes())==j['outputs']['membership12_canonical_sha256']
    assert np.isin(m24,(-1,0,1)).all() and np.isin(m12,(-1,0,1)).all() and np.all((m24==0)|(m24==m12))
    assert np.isfinite(areas).all() and (areas>0).all()
    assert np.array_equal(np.bincount(rid),[7457,28257,36249,55513,35895,3990])
    fam=j['roster']['family_by_species'];excluded=set(j['roster']['excluded_names'])
    assert set(fam)==set(names) and excluded<=set(names) and len(excluded)==40
    return names,m24,m12,areas,row,col,rid,regions,fam,excluded

def gate(rows, regions, fam, excluded):
    full={(r,s) for r,s in rows};reduced={(r,s) for r,s in rows if s not in excluded}
    def stats(v):
        ss={s for r,s in v}
        return {'species':len(ss),'genera':len({s.split('_')[0] for s in ss}),'families':len({fam[s] for s in ss}),'rows':len(v)}
    report={}
    for r in regions:
        a=stats({(rr,s) for rr,s in full if rr==r});b=stats({(rr,s) for rr,s in reduced if rr==r})
        report[r]={'full':a,'excluded':b,'region_pass':min(a['species'],b['species'])>=10 and min(a['genera'],b['genera'])>=5}
    common=[str(r) for r in regions if report[r]['region_pass']]
    cf=stats({(r,s) for r,s in full if r in common});ce=stats({(r,s) for r,s in reduced if r in common})
    return {'regions':report,'common_regions':common,'common_full':cf,'common_excluded':ce,'all_full':stats(full),'all_excluded':stats(reduced),'pass':len(common)>=4 and all(x['species']>=40 and x['genera']>=20 and x['families']>=8 for x in (cf,ce))}

def census(m,names,row,col,rid,regions,fam,excluded):
    detail=[];eligible=[]
    for j,r in enumerate(regions):
        region=rid==j;rc=np.c_[row[region],col[region]];mr=m[:,region]
        for i,s in enumerate(names):
            sel=mr[i]==1; n=int(sel.sum());k=rc[sel]
            nt=len(np.unique(k//8,axis=0));nb=len(np.unique(k//40,axis=0));good=n>=480 and nt>=15 and nb>=3
            z={'region':str(r),'species':str(s),'in_range_cells':n,'tiles96':nt,'blocks480':nb,'in_range_fraction':n/len(rc),'pass':good}
            detail.append(z)
            if good:eligible.append((str(r),str(s)))
    return {'gate':gate(eligible,regions,fam,excluded),'eligible_rows':sorted([list(a) for a in eligible]),'row_support':detail}

def main():
    p=argparse.ArgumentParser();p.add_argument('polygon_zip');p.add_argument('environment_zip');p.add_argument('out');a=p.parse_args()
    names,m24,m12,areas,row,col,rid,regions,fam,excluded=admission(a.polygon_zip,a.environment_zip)
    primary=census(m24,names,row,col,rid,regions,fam,excluded);secondary=census(m12,names,row,col,rid,regions,fam,excluded)
    o={'contract':CONTRACT,'status':'REGIONAL_EXPOSURE_SUPPORT_PASS' if primary['gate']['pass'] else 'REGIONAL_EXPOSURE_SUPPORT_STOP','scope':'support only; no environmental contrasts or ecological scores','inputs':{'polygon_zip':POLYGON_ZIP,'environment_zip':ENV_ZIP,'grid':GRID,'species':len(names),'cells':len(row)},'primary24':primary,'secondary12':secondary}
    Path(a.out).write_text(json.dumps(o,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':o['status'],'primary':primary['gate'],'secondary':secondary['gate']},indent=2))

if __name__=='__main__':main()
