"""D02: raw trait roster coverage, no ecological outcomes."""
from pathlib import Path
import argparse, io, zipfile, json, hashlib
import numpy as np
import pandas as pd

PINS = {
 'acoustic':('v34-acoustic-guild-validation.zip','81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4','candidate_table.csv','69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74'),
 'wing':('physical-wing-guild-validation.zip','fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09','primary_LSA_physical.csv','99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b'),
 'maps':('v51b-polygon-support.zip','7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7','macro_fd_v51b_membership.npz','8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e'),
 'mask':('v51b-native-env.zip','d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1','macro_fd_v51b_availability.npz','885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f')}
def sha(b): return hashlib.sha256(b).hexdigest()
def member(folder,spec):
 f,h,m,hm=spec;b=(folder/f).read_bytes();assert sha(b)==h,f
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  assert z.testzip() is None
  v=z.read(m);assert sha(v)==hm,m
 return v
def norm(x):return x.astype(str).str.strip().str.casefold().str.replace(r'\s+','_',regex=True)
def main():
 p=argparse.ArgumentParser();p.add_argument('--input-dir',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();s={k:member(a.input_dir,v) for k,v in PINS.items()}
 x=pd.read_csv(io.BytesIO(s['acoustic']));w=pd.read_csv(io.BytesIO(s['wing']));x['name']=norm(x.Species);w['name']=norm(w['scientificName.iucn']);assert len(x)==329 and len(w)==280
 for d in (x,w):assert d.name.is_unique and d.name.str.fullmatch(r'[a-z-]+_[a-z-]+').all()
 def valid(d,c):
  v=d[c].apply(pd.to_numeric,errors='coerce').to_numpy(float);return np.all(np.isfinite(v)&(v>0),axis=1)
 a2=set(x.loc[valid(x,['PF','Call  Dur','BM']),'name']);a3=set(x.loc[valid(x,['PF','Call  Dur','BM','Band']),'name']);w2=set(w.loc[valid(w,['AR','WL_N_m2']),'name']);joint=a2&w2;j3=a3&w2
 with np.load(io.BytesIO(s['maps']),allow_pickle=False) as m,np.load(io.BytesIO(s['mask']),allow_pickle=False) as f:
  names=m['names'].astype(str);assert len(names)==len(set(names))==160
  grid='863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f';assert str(m['grid_sha256'])==grid and sha(np.c_[f['row'],f['col'],f['region']].astype('<i4').tobytes())==grid
  assert list(f['regions'])==['Europe','North_America','East_Asia','South_America','Africa','Australasia'];r=f['region']==1;assert r.sum()==28257
  na=set(names[(m['guard24'][:,r]==1).any(1)]);assert len(na)==35
 mapped=set(names);assert mapped<=joint
 extra=joint-mapped
 o={'contract':'aaefb3d3f13f7d5d8e08a22e05e8afdabd2cb512','status':'RAW_TRAIT_COVERAGE_COMPLETE','inputs':PINS,'counts':{'acoustic_raw':len(x),'wing_raw':len(w),'raw_union':len(set(x.name)|set(w.name)),'raw_intersection':len(set(x.name)&set(w.name)),'valid_acoustic2':len(a2),'valid_acoustic3':len(a3),'valid_wing2':len(w2),'joint2':len(joint),'joint3':len(j3),'mapped':len(mapped),'extra_joint2':len(extra),'extra_joint3':len(j3-mapped),'NA_mapped':len(na)},'invalid_acoustic2':sorted(set(x.name)-a2),'invalid_acoustic3':sorted(set(x.name)-a3),'invalid_wing2':sorted(set(w.name)-w2),'extra_joint_names':sorted(extra),'extra_joint_families':x.set_index('name').loc[sorted(extra),'Family'].to_dict(),'NA_mapped_names':sorted(na),'optimistic_old_geometry_max_units_bound':1+len(extra),'old_geometry_target_units':5,'old_geometry_augmentation_possible_by_count':1+len(extra)>=5,'limits':'No ecological outcomes or actual survey data. Bound applies only to preserving all old-species pair/unit admissibility, not a re-ranked new design. Extra taxa are counted even if not North American.'}
 a.out.write_text(json.dumps(o,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in o.items() if k not in ('inputs','NA_mapped_names')},indent=2))
if __name__=='__main__':main()
