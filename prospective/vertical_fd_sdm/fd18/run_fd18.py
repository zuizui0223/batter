"""FD18 source-open descriptive / held-block diagnostics; no ecological calibration."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd

ap=argparse.ArgumentParser(); ap.add_argument('--source',required=True); ap.add_argument('--out',required=True); args=ap.parse_args()
out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(Path(args.source).read_bytes())=='0f858a257bf7dfb3326d64d35e3c2c48953c2d3b3cf42fe29e298a54d8187907'
z=zipfile.ZipFile(args.source); assert z.testzip() is None
receipt=json.loads(z.read('receipt.json'))
for r in receipt['records']: assert sha(z.read(r['name']))==r['sha256']
a=pd.read_csv(z.open('haw__bat_activity_transects_EN.txt'),sep='\t'); assert a.shape==(2436,10)
keys=['survey_night','study_site','multicopter','habitat','transect_replicate']
assert not a.duplicated(keys+['recording_height','species']).any()
assert not a.isna().any().any() and (a.bat_activity>=0).all() and (a.bat_activity%1==0).all()
assert a.groupby(keys).size().eq(28).all() and a.groupby(keys).ngroups==87
assert set(a.recording_height)=={'104m','ground'}
assert set(a.echolocation_group)=={'Myotis','Nyctaloid','Pipistrelloid'}
assert a.groupby('recording_height').bat_activity.sum().to_dict()=={'104m':1628,'ground':12921}
summary=[]; folds=[]; pred=[]
for scope, raw, label in [('groups',a,'echolocation_group'),('priority',a[a.species.isin(['Nlei','Nnoc'])],'species')]:
    tab=raw.groupby(keys+[label,'recording_height']).bat_activity.sum().unstack(fill_value=0).reset_index().rename(columns={label:'label','104m':'upper'})
    tab['total']=tab.upper+tab.ground
    for th in [1,5,10]:
        d=tab[tab.total>=th].copy(); d['y']=d.upper/d.total
        for block in ['study_site','survey_night']:
            allpred=[]
            for held,te in d.groupby(block):
                tr=d[d[block]!=held]
                for _,r in te.iterrows():
                    g=tr[tr.label==r.label]; h=g[g.habitat==r.habitat]
                    if len(g)==0:continue
                    G=(g.y.sum()+.5)/(len(g)+1); GH=(h.y.sum()+2*G)/(len(h)+2)
                    for model,p in [('N',.5),('G',G),('GH',GH)]:
                        allpred.append(dict(scope=scope,threshold=th,block=block,held=held,**{k:r[k] for k in keys},label=r.label,model=model,y=r.y,p=p,total=int(r.total),ce=-r.y*np.log(p)-(1-r.y)*np.log1p(-p),mae=abs(r.y-p),donors=len(g),habitat_donors=len(h)))
            if not allpred:continue
            P=pd.DataFrame(allpred);pred.append(P)
            assert P.groupby(keys+['label','model']).size().eq(1).all()
            assert P.groupby(keys+['label']).size().eq(3).all()
            assert P.p.between(0,1,inclusive='neither').all()
            f=P.groupby(['held','model']+keys)[['ce','mae']].mean().groupby(['held','model']).mean().reset_index()
            f['scope']=scope;f['threshold']=th;f['block']=block;folds.append(f)
            for m,g in f.groupby('model'):
                summary.append(dict(scope=scope,threshold=th,block=block,model=m,held_blocks=g.held.nunique(),rows=len(P[P.model==m]),eligible_rows=len(d),ce=g.ce.mean(),mae=g.mae.mean()))
pd.DataFrame(summary).to_csv(out/'haw_cv.csv',index=False);pd.concat(folds).to_csv(out/'haw_folds.csv',index=False);pd.concat(pred).to_csv(out/'haw_predictions.csv',index=False)
for label in ['echolocation_group','species']:
    a.groupby(['study_site','habitat',label,'recording_height']).bat_activity.sum().unstack(fill_value=0).reset_index().to_csv(out/f'haw_{label}_margins.csv',index=False)
# actual coordinate diagnostic, no conversion to AGL
b=pd.read_csv(z.open('solar.csv'),sep=';',decimal=','); assert b.shape==(15346,21)
for col in ['z (m)','-dz (m)','+dz (m)']: assert np.isfinite(b[col]).all()
assert (b['-dz (m)']<=b['z (m)']).all() and (b['z (m)']<=b['+dz (m)']).all()
id='Trajectory_identifier'; invariant=['id_site','typeSite','Species_corrected','date']; assert b.groupby(id)[invariant].nunique().eq(1).all().all()
t=b.groupby(id).agg(n=('z (m)','size'),z=('z (m)','median'),lo=('-dz (m)','median'),hi=('+dz (m)','median'),**{c:(c,'first') for c in invariant}).reset_index()
assert len(t)==1319 and (t.lo<=t.z).all() and (t.z<=t.hi).all()
sites=t[['id_site','typeSite','date']].drop_duplicates().copy(); sites['pair']=sites.id_site.str.split('_').str[:2].str.join('_')
assert sites.groupby(['pair','typeSite']).size().eq(1).all()
valid=sites.groupby('pair').typeSite.agg(lambda x:set(x)=={'C','T'}); complete=valid[valid].index
assert len(complete)==12 and len(sites)==29
s=t.merge(sites,on=['id_site','typeSite','date'],validate='many_to_one')
# every code gets coverage, only named priorities used for explicit species interpretation
s.to_csv(out/'solar_trajectory_medians.csv',index=False)
rows=[]; cov=[]
for mp in [1,3,5]:
    q=s[s.n>=mp]
    for (code,typ),g in q.groupby(['Species_corrected','typeSite']):
        cov.append(dict(min_points=mp,code=code,type=typ,tracks=len(g),sites=g.id_site.nunique(),points=g.n.sum(),mean_median_z=g.z.mean(),mean_median_lo=g.lo.mean(),mean_median_hi=g.hi.mean()))
    g=q[q.pair.isin(complete)].groupby(['pair','Species_corrected','typeSite']).agg(n=('z','size'),z=('z','mean'),lo=('lo','mean'),hi=('hi','mean')).reset_index()
    for mt in [1,3,5]:
        for (pair,code),h in g.groupby(['pair','Species_corrected']):
            if set(h.typeSite)!={'C','T'} or h.n.min()<mt:continue
            c=h.set_index('typeSite').loc['C']; tr=h.set_index('typeSite').loc['T']
            d=tr.z-c.z; lo=tr.lo-c.hi; hi=tr.hi-c.lo; assert lo<=d<=hi
            rows.append(dict(min_points=mp,min_tracks=mt,pair=pair,code=code,n_C=c.n,n_T=tr.n,delta=d,lower=lo,upper=hi,robust_positive=lo>0,robust_negative=hi<0))
pd.DataFrame(cov).to_csv(out/'solar_coverage.csv',index=False);p=pd.DataFrame(rows);p.to_csv(out/'solar_pairs.csv',index=False)
agg=p.groupby(['min_points','min_tracks','code']).agg(pairs=('pair','size'),n_C=('n_C','sum'),n_T=('n_T','sum'),delta=('delta','mean'),lower=('lower','mean'),upper=('upper','mean'),robust_positive=('robust_positive','sum'),robust_negative=('robust_negative','sum')).reset_index();agg.to_csv(out/'solar_pair_summary.csv',index=False)
# Reference verified original printed table, not reconstructed counts for individual taxa.
news=pd.DataFrame([('canopy',18,80,82,.89,'Hd;Ma;Nb;Vp'),('subcanopy',9.5,49,55,.54,'Hd;Ma;Nb;Vp;Rm;Nr*'),('ground',2.5,62,68,.69,'Ma;Nb;Rm;Nr*')],columns=['stratum','mic_m','sonar_passes','all_observations','sonar_per_min','reported_codes']); news.to_csv(out/'whybird_table2.csv',index=False)
result={'status':'DIAGNOSTIC_ONLY_NO_FOREST_CALIBRATION','source_sha256':sha(Path(args.source).read_bytes()),'haw':{'surveys':87,'nights':a.survey_night.nunique(),'sites':a.study_site.nunique(),'labels':a.species.nunique(),'zero_rows':int((a.bat_activity==0).sum()),'totals':a.groupby('recording_height').bat_activity.sum().to_dict(),'priority_labels':{'Nlei':'Nyctalus leisleri','Nnoc':'Nyctalus noctula'}},'solar':{'positions':len(b),'trajectories':len(t),'positive_site_labels':len(sites),'nominal_complete_pairs':len(complete),'all_pair_labels':len(valid),'coordinate_reference':'microphone 1, not AGL','reported_paper_positions':15273,'reported_paper_trajectories':1317,'priority_labels':{'Nyclei':'Nyctalus leisleri','Nycnoc':'Nyctalus noctula'}},'whybird':{'source_page':34,'site_count':1,'nights':2,'priority_species':['Miniopterus australis','Rhinolophus megaphyllus'],'rounded_text_composition':{'canopy_Ma':.88,'ground_Rm':.76},'note':'Rounded composition statements, no complete species-by-stratum count table; no count imputation.'},'strict_admitted':0}
(out/'receipt.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(result,indent=2)); print(pd.DataFrame(summary).query('threshold==5').to_string(index=False));print(agg.query('min_points==3 and code in ["Nyclei","Nycnoc"]').to_string(index=False));print(pd.DataFrame(cov).query('min_points==3 and code in ["Nyclei","Nycnoc"]').to_string(index=False))
