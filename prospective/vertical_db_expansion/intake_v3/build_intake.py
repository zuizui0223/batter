"""Append audited source-native observations, never change frozen model inputs."""
from pathlib import Path
import csv, sqlite3, sys, json, hashlib
import pandas as pd
P=Path(__file__).parent
db=sqlite3.connect(sys.argv[1])
f=lambda name:pd.read_csv(P/name,keep_default_na=False)
def put(name,frame):
    frame.to_sql(name,db,index=False,if_exists='fail')
p=f('palanan2017.csv')
assert p.understory.sum()==91 and p.canopy.sum()==1152
assert (p.understory+p.canopy==p.ridge+p.stream+p.edge).all()
frozen=pd.read_sql("select taxon_original,layer,count,effort_m2h from binary_observations where landscape_id='Palanan'",db)
for _,r in p.iterrows():
    rows=frozen[frozen.taxon_original==r.taxon_original.lower().replace(' ','_')].set_index('layer')
    assert len(rows)==2 and rows.loc['lower','count']==r.understory and rows.loc['upper','count']==r.canopy
    assert rows.loc['lower','effort_m2h']==303264 and rows.loc['upper','effort_m2h']==95472
p['source_doi']='10.3161/15081109ACC2017.19.2.007';p['locator']='Appendix p318; Table 1 p308'
p['admission']='historically exposed; exact archive count verification; additional trait and landscape margins, not joint height x landscape counts'
p['understory_effort_m2h']=303264;p['canopy_effort_m2h']=95472;p['each_landscape_effort_m2h']=132912
put('macro_palanan2017_audit',p)
m=f('pounsin2018.csv')
out=[]
for _,r in m.iterrows():
    for site in m.columns[1:]:
        n,_,layer=str(r[site]).partition(':')
        n=int(n)
        out.append(dict(taxon_original=r.taxon_original,site=site,site_total=n,strata_reported=layer,forest='Hulu Terengganu' if site in ['SBW','SDES','TM','BB'] else 'Setiu Wetland BRIS',status='conflict_zero_with_stratum' if n==0 and layer else 'multiple_strata_counts_unknown' if '|' in layer else 'site_total_only' if n==0 else 'single_reported_stratum_unverified',source_doi='10.21315/tlsr2018.29.1.4',locator='Appendix C p68',admission='auxiliary; mixed harp/mist; prose disagrees with some stratum cells; no paired-effort model'))
m=pd.DataFrame(out)
assert m.site_total.sum()==170 and m.groupby('site').site_total.sum().to_dict()==dict(SBW=45,SDES=21,TM=5,BB=39,KLN=40,KF=3,KGB=9,TB=8)
put('macro_pounsin2018_site_stratum',m)
n=f('nigeria2019_corrected.csv')
sites=['A1','A2','C1','C2','B1','B2']; num=n[sites].apply(pd.to_numeric,errors='coerce').fillna(0)
assert (num.sum(axis=1)==n.total).all()
assert list(num.sum())==[122,8,53,11,41,4]
n['source_doi']='10.11609/jott.5294.11.14.14788-14801';n['locator']='Table 1 p14792; publisher HTML verifies corrected cells';n['admission']='site totals only; A2 and B2 canopy-only effort, other sites mixed ground and canopy; not independent paired counts'
put('macro_nigeria2019_site_corrected',n)
eff=pd.DataFrame(dict(site=sites,canopy_net_nights=[27.4,5,8,17.3,22,1.5],ground_net_nights=[42.5,None,34,20,25,None],site_total=list(num.sum()),source_doi=n.source_doi.iloc[0]))
put('macro_nigeria2019_effort',eff)
a=f('abstract_review.csv'); assert len(a)==660 and (a.abstract_available.astype(int).sum()==606)
put('macro_candidate_abstract_review',a)
assert db.execute('pragma integrity_check').fetchone()[0]=='ok'
print(json.dumps(dict(abstract_records=len(a),abstracts=606,regional_records=int(a.africa_asia_title_hint.astype(int).sum()),regional_review=a[a.africa_asia_title_hint.astype(int)==1].review.value_counts().to_dict(),palanan_counts_verified=1243,palanan_trait_rows=len(p),pounsin_sites=8,pounsin_site_species_cells=len(m),pounsin_captures=170,nigeria_counts_reconciled=239,nigeria_canopy_only_site_captures=12,new_primary_forests=0,frozen_binary_rows=db.execute('select count(*) from binary_observations').fetchone()[0],integrity='ok'),indent=2))
db.close()
