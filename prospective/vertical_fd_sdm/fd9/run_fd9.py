"""FD9A: descriptive analysis of archived paired acoustic hours, not deployment effort or occupancy.
Data: Gomes, Appel & Barber (2020), doi:10.7717/peerj.10591; v2 doi:10.5281/zenodo.4265167, CC BY 4.0.
Frozen diagnostic commit 0fd0fa79f2202882534cdf82f33d1d32b238cae9.
"""
from pathlib import Path
import hashlib,json,zipfile,sys
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
source=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/mnt/data/fd9-source-intake.zip')
traits=Path(sys.argv[2]) if len(sys.argv)>2 else Path('/mnt/data/crane-physical-lsa-crosswalk.zip')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(source)=='533c66a7e7609461c2357d4fa3506fe958caff4430e5debee0323a9ccf9f9d79'
assert sha(traits)=='fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09'
Z=zipfile.ZipFile(source);assert Z.testzip() is None
receipt=json.loads(Z.read('receipt.json'));assert len(receipt['records'])==5
for x in receipt['records']:
 b=Z.read('raw/gomes__'+x['file']);assert hashlib.md5(b).hexdigest()==x['expected_md5']==x['md5'];assert hashlib.sha256(b).hexdigest()==x['sha256']
d=pd.read_csv(Z.open('raw/gomes__Bats.csv'));u=pd.read_csv(Z.open('raw/gomes__Bats_Unconsolidated.csv'))
assert len(d)==7854 and len(u)==16123
KEY=['DAY','HOUR','Tower','Canopy','Bat'];H=KEY[:-1];P=H[:-1]
assert not d.duplicated(KEY).any();assert not d[KEY+['Number']].isna().any().any();assert (d.Number>=0).all();assert (d.Number==d.Number.astype(int)).all()
u['DAY']=pd.to_datetime(u.DATE,format='%d/%m/%Y').dt.day-(u.HOUR<7).astype(int);u[['Canopy','Tower']]=u.Position_color.str.split('.',expand=True);u['Bat']=u.MANUAL_ID.str.lower()
raw=u.groupby(KEY).size();arch=d.set_index(KEY).Number;replay=pd.concat([raw.rename('raw'),arch.rename('arch')],axis=1).fillna(0);assert (replay.raw==replay.arch).all();assert d.Number.sum()==len(u)
# Table 1 species labels and author R-code label mapping; complexes are not assigned species traits.
MAP={'pertri':'peropteryx_trinitatis','sacgym':'saccopteryx_gymnura','mol1':'molossus_molossus','ptegym':'pteronotus_gymnonotus','pterub':'pteronotus_rubiginosus','myorip':'myotis_riparius','pteali':'pteronotus_alitonus','corbre':'cormura_brevirostris','saclep':'saccopteryx_leptura','perkap':'peropteryx_kappleri','cen1':'centronycteris_maximiliani','sacbil':'saccopteryx_bilineata','permac':'peropteryx_macrotis'}
# Published Table 1 margins, (below,above), used only as checksum for source code translation.
MARG={'pertri':(0,1),'ptesp':(0,1),'sacgym':(1,0),'dic.sp':(2,3),'mol1':(0,20),'ptegym':(2,19),'pterub':(20,15),'vesp2':(0,37),'vesp1':(69,3),'phyllo':(13,84),'myorip':(203,2),'myosp':(143,88),'molossidae3':(55,198),'mol2':(57,214),'pteali':(362,4),'corbre':(10,379),'saclep':(397,671),'perkap':(280,1264),'cen1':(1270,944),'sacbil':(1018,3512),'permac':(70,4692)}
a=d.groupby(['Bat','Canopy']).Number.sum().unstack();assert set(a.index)==set(MARG)
for k,v in MARG.items():assert tuple(a.loc[k,['below','above']])==v,(k,v,a.loc[k])
T=zipfile.ZipFile(traits);assert T.testzip() is None
tr=pd.read_csv(T.open('primary_LSA_physical.csv'));tr['name']=tr['scientificName.iucn'].str.lower().str.replace(' ','_',regex=False);assert len(tr)==280 and tr.name.is_unique
x=np.log(tr.set_index('name')[['AR','WL_N_m2','mass_g_physical']]);assert np.isfinite(x).all().all();x=(x-x.mean())/x.std(ddof=0)
strict={k:v for k,v in MAP.items() if v in x.index};assert len(strict)==3
support=a.copy();support['species']=[MAP.get(k,'') for k in support.index];support['exact_species']=support.species!='';support['strict_traits']=support.index.isin(strict);support['total']=support.below+support.above;support.to_csv(OUT/'taxon_support.csv')
hours=d.groupby(H).Number.sum().rename('counts').reset_index();assert len(hours)==374 and hours.counts.min()>0
assert len(raw.reset_index()[H].drop_duplicates())==len(hours)
sets={tuple(r) for r in hours[H].itertuples(index=False,name=None)};assert sets=={tuple(r) for r in raw.reset_index()[H].itertuples(index=False,name=None)}
# A, B, C denote archived support, paired heights, paired heights at both towers.
def cohort(d,design):
 if design=='A':return d.copy()
 h=d[H].drop_duplicates();pairs=h.groupby(P).size();p=pairs[pairs==2].reset_index()[P]
 if design=='C':
  n=p.groupby(['DAY','HOUR']).size();p=p.merge(n[n==2].reset_index()[['DAY','HOUR']],on=['DAY','HOUR'],validate='many_to_one')
 return d.merge(p,on=P,validate='many_to_one')
metric_checks=0;maxerr=0

def metrics(g,roster,weight):
 global metric_checks,maxerr
 if roster=='exact':g=g[g.Bat.isin(MAP)]
 elif roster=='strict':g=g[g.Bat.isin(strict)]
 A=g.groupby(['Bat','Canopy']).Number.sum().unstack(fill_value=0).reindex(columns=['below','above'],fill_value=0);A=A[A.sum(1)>0]
 C=A.to_numpy(float);tot=C.sum();n=len(A);low,high=C.sum(0)
 ret=dict(taxa=n,passes=int(tot),below=int(low),above=int(high),upper_share=float(high/tot) if tot else None,gamma=None,alpha=None,beta_fraction=None)
 if n<2 or min(low,high)<=0:return ret
 J=C/tot if weight=='count' else (C/C.sum(1)[:,None])/n
 p=J.sum(1);w=J.sum(0);p_h=J/w
 D=cdist(x.loc[[strict[k] for k in A.index]],x.loc[[strict[k] for k in A.index]]) if roster=='strict' else 1-np.eye(n)
 gam=float(p@D@p);alp=float(sum(w[h]*(p_h[:,h]@D@p_h[:,h]) for h in range(2)))
 b=gam-alp;cross=float(w[0]*w[1]*(2*p_h[:,0]@D@p_h[:,1]-p_h[:,0]@D@p_h[:,0]-p_h[:,1]@D@p_h[:,1]));err=abs(b-cross);assert err<1e-10 and b>=-1e-10;metric_checks+=1;maxerr=max(maxerr,err)
 # Independent direct sum and identity-distance shortcut.
 direct=sum(p[i]*p[j]*D[i,j] for i in range(n) for j in range(n));assert abs(direct-gam)<1e-10;metric_checks+=1
 if roster!='strict':
  e=abs(b-w.prod()*np.sum((p_h[:,0]-p_h[:,1])**2));assert e<1e-10;metric_checks+=1;maxerr=max(maxerr,e)
 ret.update(gamma=gam,alpha=alp,beta_fraction=max(0.,b/gam));return ret

def calc(g,meta):
 return [dict(**meta,roster=r,weight=w,**metrics(g,r,w)) for r in ['all','exact','strict'] for w in ['count','equal_species']]
coverage=[];overall=[];temporal=[];odds=[]
for window in ['primary','include_dawn']:
 dd=d[d.HOUR!=6] if window=='primary' else d
 for design in ['A','B','C']:
  v=cohort(dd,design)
  for tower,g in [('pooled',v),*list(v.groupby('Tower'))]:
   h=g[H].drop_duplicates();p=h.groupby(P).size();days=g.DAY.nunique();nominal=9*(12 if window=='primary' else 13)*(4 if tower=='pooled' else 2)
   coverage.append(dict(window=window,design=design,tower=tower,hour_keys=len(h),paired_tower_hours=int((p==2).sum()),nights=days,nominal_integer_bin_count=nominal,passes=int(g.Number.sum()),coverage_of_nominal_bin_grid=len(h)/nominal,**{k+'_keys':int((h.Canopy==k).sum()) for k in ['below','above']}))
   overall.extend(calc(g,dict(window=window,design=design,tower=tower)))
  if design not in ['B','C']:continue
  for tower,g in v.groupby('Tower'):
   for day,h in g.groupby('DAY'):
    e=h[h.HOUR.isin([18,19,20])];l=h[h.HOUR.isin([3,4,5])]
    if e.empty or l.empty:continue
    meta=dict(window=window,design=design,tower=tower,day=int(day),early_bins=e.HOUR.nunique(),late_bins=l.HOUR.nunique())
    temporal.extend(calc(e,dict(**meta,period='early')));temporal.extend(calc(l,dict(**meta,period='late')))
   # pooled code-level odds in nights with both periods, descriptive
   good=[day for day,h in g.groupby('DAY') if h.HOUR.isin([18,19,20]).any() and h.HOUR.isin([3,4,5]).any()]
   gg=g[g.DAY.isin(good)]
   if len(gg):
    def pair(h):return h.groupby(['Bat','Canopy']).Number.sum().unstack(fill_value=0).reindex(index=sorted(d.Bat.unique()),columns=['below','above'],fill_value=0)
    e=pair(gg[gg.HOUR.isin([18,19,20])]);l=pair(gg[gg.HOUR.isin([3,4,5])]);
    for code in e.index:
     if e.loc[code].sum()==0 or l.loc[code].sum()==0:continue
     ee=float(np.log((e.loc[code,'above']+.5)/(e.loc[code,'below']+.5)));ll=float(np.log((l.loc[code,'above']+.5)/(l.loc[code,'below']+.5)))
     odds.append(dict(window=window,design=design,tower=tower,code=code,exact=code in MAP,early_above=int(e.loc[code,'above']),early_below=int(e.loc[code,'below']),late_above=int(l.loc[code,'above']),late_below=int(l.loc[code,'below']),early_logodds=ee,late_logodds=ll,delta=ll-ee,opposite_sign=bool(ee*ll<0)))
C=pd.DataFrame(coverage);O=pd.DataFrame(overall);V=pd.DataFrame(temporal);R=pd.DataFrame(odds)
C.to_csv(OUT/'coverage.csv',index=False);O.to_csv(OUT/'composition.csv',index=False);V.to_csv(OUT/'temporal.csv',index=False);R.to_csv(OUT/'temporal_code_odds.csv',index=False)
idx=['window','design','tower','day','roster','weight'];wide=V.pivot(index=idx,columns='period',values='beta_fraction').dropna().reset_index();wide['delta']=wide.late-wide.early
wide.to_csv(OUT/'temporal_contrasts.csv',index=False)
S=wide.groupby(['window','design','tower','roster','weight']).agg(nights=('day','size'),early=('early','mean'),late=('late','mean'),delta=('delta','mean'),mean_abs_delta=('delta',lambda v:np.abs(v).mean())).reset_index();S.to_csv(OUT/'temporal_summary.csv',index=False)
# Explicit validation of match coverage and raw reconciliation independently via Python sets.
for _,v in C.iterrows():
 h=[k for k in sets if (v.window!='primary' or k[1]!=6)];hs=set(h)
 def keep(k):
  d,i,t,c=k;other='above' if c=='below' else 'below';op='green' if t=='red' else 'red'
  return v.design=='A' or ((d,i,t,other) in hs and (v.design=='B' or ((d,i,op,'above') in hs and (d,i,op,'below') in hs)))
 n=sum(keep(k) and (v.tower=='pooled' or v.tower==k[2]) for k in h);assert n==v.hour_keys;metric_checks+=1
res={'status':'SOURCE_RETRIEVED_OBSERVATION_DIAGNOSTIC_ONLY_NO_FD_PROMOTION','source_archive_sha256':sha(source),'source_crc_pass':True,'published_margins_replayed':42,'raw_hour_taxon_cells_replayed':int(len(replay)),'rows':len(d),'passes':len(u),'recorded_hour_keys':len(hours),'all_zero_hours':int(hours.counts.eq(0).sum()),'exact_species':len(MAP),'strict_measured_species':len(strict),'strict_passes':int(support.loc[support.strict_traits,'total'].sum()),'nominal_exact_species_passes':int(support.loc[support.exact_species,'total'].sum()),'strict_names':strict,'numerical_checks':metric_checks,'max_numeric_error':maxerr,'dryad_errors':receipt['errors'],'gate':False,'limitation':'Observed-positive hour archive, no independent effort or local canopy measurements; one study, two towers; above-canopy signal not within-RH98 calibration.'}
(OUT/'receipt.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2));print('\nCOVERAGE PRIMARY\n',C.query("window=='primary'").to_string(index=False));print('\nOVERALL PRIMARY\n',O.query("window=='primary' and weight=='equal_species' and roster=='exact'").to_string(index=False));print('\nTEMPORAL\n',S.query("window=='primary' and roster=='exact' and weight=='equal_species'").to_string(index=False));print('\nCODE SIGN CHANGES\n',R.query("window=='primary' and exact").groupby(['design','tower']).opposite_sign.agg(['sum','size']).to_string())
