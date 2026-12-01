"""D01: trait-only feasibility; never reads biological response data."""
import argparse
import hashlib
import io
import itertools
import json
import re
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix
from scipy.stats import rankdata

CONTRACT = '5f24daaa41d847adc1d4f15533c55b2f375bd70f'
SOURCES = {
    'maps': ('v51b-polygon-support.zip', '7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7', 'macro_fd_v51b_membership.npz', '8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e'),
    'mask': ('v51b-native-env.zip', 'd08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1', 'macro_fd_v51b_availability.npz', '885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f'),
    'acoustic': ('v34-acoustic-guild-validation.zip', '81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4', 'candidate_table.csv', '69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74'),
    'wing': ('physical-wing-guild-validation.zip', 'fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09', 'primary_LSA_physical.csv', '99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b'),
    'phylogeny': ('v55b-regional-exposure.zip', 'f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b', 'macro_fd_v55b_phylo.npz', 'd969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69'),
}
GRID = '863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f'

def sha(b):
    return hashlib.sha256(b).hexdigest()

def load_member(folder, spec):
    fn, hz, member, hm = spec
    raw = (folder / fn).read_bytes()
    assert sha(raw) == hz, f'{fn}: archive SHA mismatch'
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        b = z.read(member)
    assert sha(b) == hm, f'{member}: member SHA mismatch'
    return b

def norm(x):
    return re.sub(r'\s+', '_', str(x).strip().casefold())

def read_inputs(folder):
    raw = {k: load_member(folder, v) for k, v in SOURCES.items()}
    with np.load(io.BytesIO(raw['maps']), allow_pickle=False) as m, np.load(io.BytesIO(raw['mask']), allow_pickle=False) as f:
        names = m['names'].astype(str)
        assert len(names) == len(set(names)) == 160
        assert str(m['grid_sha256']) == GRID
        assert sha(np.c_[f['row'], f['col'], f['region']].astype('<i4').tobytes()) == GRID
        assert list(f['regions']) == ['Europe','North_America','East_Asia','South_America','Africa','Australasia']
        assert m['guard24'].shape == (160, 167361)
        region = f['region'] == 1
        assert region.sum() == 28257
        inside = m['guard24'][:, region] == 1
    a = pd.read_csv(io.BytesIO(raw['acoustic'])); a['species'] = a.Species.map(norm)
    w = pd.read_csv(io.BytesIO(raw['wing'])); w['species'] = w['scientificName.iucn'].map(norm)
    assert a.species.is_unique and w.species.is_unique
    d = a.merge(w[['species','AR','WL_N_m2','mass_g_physical']], on='species', validate='one_to_one').set_index('species')
    assert set(names) <= set(d.index)
    d = d.loc[names].copy()
    values = d[['AR','WL_N_m2','PF','Call  Dur','Band','BM','mass_g_physical']].to_numpy(float)
    assert np.isfinite(values).all() and (values>0).all()
    with np.load(io.BytesIO(raw['phylogeny']), allow_pickle=False) as p:
        pn = p['names'].astype(str); K = p['cov']
        assert set(pn) == set(names) and len(pn) == len(set(pn)) == 160
        ix = pd.Index(pn).get_indexer(names); K = K[np.ix_(ix,ix)]
    assert np.allclose(K, K.T, atol=1e-10) and np.allclose(np.diag(K),1,atol=1e-10)
    assert np.linalg.eigvalsh(K).min() >= -1e-8
    keep = inside.any(1)
    d = d.iloc[np.flatnonzero(keep)].copy()
    return d, K[np.ix_(keep,keep)], inside[keep]

def scale_rank(x):
    return (rankdata(x, method='average')-1)/(len(x)-1)

def pair_geometry(d,K,inside,acoustic_cols):
    x = np.log(d[['AR','WL_N_m2'] + acoustic_cols].to_numpy(float))
    sd=x.std(0,ddof=1); assert (sd>0).all()
    z=(x-x.mean(0))/sd
    mass=np.log(d.BM.to_numpy(float))
    p=np.array(list(itertools.combinations(range(len(d)),2)), dtype=int)
    i,j=p.T; delta=z[i]-z[j]
    a=pd.DataFrame({'i':i,'j':j,
        'wing_distance':np.linalg.norm(delta[:,:2],axis=1),
        'call_distance':np.linalg.norm(delta[:,2:],axis=1),
        'mass_mean':(mass[i]+mass[j])/2,
        'mass_difference':np.abs(mass[i]-mass[j]),
        'phylo_separation':1-K[i,j],
        'shared_forest_cells':np.count_nonzero(inside[i]&inside[j],axis=1)})
    for c in ['wing_distance','call_distance','mass_mean','mass_difference','phylo_separation']:
        a[c+'_rank']=scale_rank(a[c].to_numpy())
    wr,cr=a.wing_distance_rank,a.call_distance_rank
    a['class']=np.where((wr<=.25)&(cr>=.75),'A',np.where((cr<=.25)&(wr>=.75),'B','other'))
    return a, {'features':['AR','WL_N_m2']+acoustic_cols,'log_means':x.mean(0).tolist(),'log_sd':sd.tolist()}

def feasible_units(pairs, allowed, *, calipers, shared):
    x=pairs[pairs.i.isin(allowed)&pairs.j.isin(allowed)]
    if shared:x=x[x.shared_forest_cells>0]
    A=x[x['class']=='A']; B=x[x['class']=='B']
    out=[]
    for ia,a in A.iterrows():
        for ib,b in B.iterrows():
            sp=(int(a.i),int(a.j),int(b.i),int(b.j))
            if len(set(sp))!=4:continue
            if calipers:
                if abs(a.wing_distance_rank-b.call_distance_rank)>.15+1e-12:continue
                if abs(a.call_distance_rank-b.wing_distance_rank)>.15+1e-12:continue
                if any(abs(a[c]-b[c])>.25+1e-12 for c in ['mass_mean_rank','mass_difference_rank','phylo_separation_rank']):continue
            out.append((int(ia),int(ib),sp))
    return A,B,out

def maximum_packing(units,n):
    if not units:return {'max_units':0,'optimal':True,'candidate_units':0,'selected':[],'mip_gap':0.}
    nr=len(units);rr=[];cc=[]
    for k,(_,_,sp) in enumerate(units):
        assert len(set(sp))==4
        rr.extend(sp);cc.extend([k]*4)
    X=coo_matrix((np.ones(len(rr)),(rr,cc)),shape=(n,nr)).tocsc()
    r=milp(-np.ones(nr),integrality=np.ones(nr),bounds=Bounds(0,1),constraints=LinearConstraint(X,0,1),options={'time_limit':90.,'mip_rel_gap':0.})
    assert r.status==0 and r.success, f'exact optimizer stop {r.status}'
    assert np.allclose(r.x,np.rint(r.x),atol=1e-6)
    v=np.flatnonzero(r.x>.5);chosen=[units[k] for k in v]
    seen=[i for _,_,sp in chosen for i in sp];assert len(seen)==len(set(seen))
    assert abs(-r.fun-len(v))<1e-6
    return {'max_units':len(v),'optimal':True,'candidate_units':nr,'selected':chosen,'mip_gap':float(r.mip_gap)}

def detail_pair(r,names):
    return {'species':[str(names[int(r.i)]),str(names[int(r.j)])],
        **{k:(int(r[k]) if k=='shared_forest_cells' else float(r[k])) for k in ['wing_distance','call_distance','mass_mean_rank','mass_difference_rank','phylo_separation_rank','wing_distance_rank','call_distance_rank','shared_forest_cells']},
        'class':str(r['class'])}

def census(d,K,inside,acoustic_cols):
    names=d.index.tolist();n=len(names);p,scales=pair_geometry(d,K,inside,acoustic_cols)
    results={}
    for cohort,allow in [('full',set(range(n))),('exclude_Corynorhinus',{i for i,s in enumerate(names) if not s.startswith('corynorhinus_')})]:
        results[cohort]={}
        for tag,cal,share in [('unconstrained',False,False),('calipers_only',True,False),('primary',True,True)]:
            a,b,units=feasible_units(p,allow,calipers=cal,shared=share)
            r=maximum_packing(units,n)
            chosen=r.pop('selected')
            r['selected']=[{'A':detail_pair(p.loc[ia],names),'B':detail_pair(p.loc[ib],names)} for ia,ib,sp in chosen]
            selected={names[i] for _,_,sp in chosen for i in sp}
            r['selected_genera']=len({s.split('_')[0] for s in selected})
            r['A_pairs']=len(a);r['B_pairs']=len(b);r['candidate_species']=len(allow)
            r['necessary_pass']=r['max_units']>=5 and r['selected_genera']>=5
            results[cohort][tag]=r
    return {'scales':scales,'pairs':int(len(p)),'candidate_edges':[detail_pair(r,names) for _,r in p[p['class'].isin(['A','B'])].iterrows()], 'designs':results,'primary_pass':all(results[k]['primary']['necessary_pass'] for k in results)}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--input-dir',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);args=ap.parse_args()
    o={'status':'START','contract':CONTRACT,'scope':'Existing map/trait candidate roster; no NABat confirmed survey or ecological response','inputs':SOURCES}
    d,K,inside=read_inputs(args.input_dir)
    assert len(d)>=4
    o.update(n_species=len(d),n_genera=len({s.split('_')[0] for s in d.index}),n_families=d.Family.str.strip().str.casefold().nunique(),roster=d.index.tolist(),inside_forest_cells=dict(zip(d.index,inside.sum(1).tolist())))
    o['primary_2_descriptor']=census(d,K,inside,['PF','Call  Dur'])
    if o['primary_2_descriptor']['primary_pass']:
        o['secondary_3_descriptor']=census(d,K,inside,['PF','Call  Dur','Band'])
    else:o['secondary_3_descriptor']={'status':'NOT_RUN_PRIMARY_SUPPORT_STOP'}
    o['status']='PAIR_GEOMETRY_SUPPORT_PASS' if o['primary_2_descriptor']['primary_pass'] else 'PAIR_GEOMETRY_SUPPORT_STOP'
    args.out.write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'status':o['status'],'species':o['n_species'],'genera':o['n_genera'],'families':o['n_families'], 'designs':{cohort:{tag:{k:v for k,v in r.items() if k!='selected'} for tag,r in designs.items()} for cohort,designs in o['primary_2_descriptor']['designs'].items()}},indent=2))

if __name__=='__main__':main()
