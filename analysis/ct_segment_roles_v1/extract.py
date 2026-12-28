from pathlib import Path
import hashlib,pandas as pd,numpy as np
from read_xdr import read_array
O=Path(__file__).resolve().parent;R=O.parents[1]
P=O/'inputs'
_,h,d=read_array(P/'handwing_array_nov_08_2023.RData')
_,r,e=read_array(P/'radius_array_nov_08_2023.RData')
assert h.shape==(18,2,111) and r.shape==(63,3,111) and d[2]==e[2]
assert np.all(h[:,0,:]==0) and np.all(h[0,1,:]==0)
assert d[0][8:12]==[f'Finger_II_phalanx_{i}' for i in range(1,5)] and d[0][15:18]==[f'Finger_IV_phalanx_{i}' for i in range(1,4)]
assert e[0][0]=='Radius_Facet_humerus_capitulum' and e[0][13]=='Radius_Distal_ventral_projection'
m=pd.read_csv(P/'Bat_CT_process_list_Andrew_only_upload_copy.csv').set_index('Shi_match')
assert m.index.is_unique and set(d[2])==set(m.loc[d[2]].index)
s=pd.read_csv(R/'database/tables/species.csv.gz').set_index('accepted_key')
a=pd.read_csv(R/'database/tables/species_names.csv.gz')
norm=lambda v:str(v).lower().replace(' ','_')
a['norm']=a.name_in_source.map(norm)
aliases=a.groupby('norm').accepted_key.agg(lambda x:sorted(set(x.dropna()))).to_dict()
def resolve(k):
 k=norm(k)
 if k in s.index:return k
 x=aliases.get(k,[])
 return x[0] if len(x)==1 and x[0] in s.index else None
# Exclusions based on source metadata before looking at ecological outcomes.
severe={'Rousettus_aegyptiacus','Rhinolophus_hipposideros','Rhogeessa_aeneus','Myotis_atacamensis','Desmodus_rotundus','Erophylla_bombifrons','Pteropus_alecto','Hipposideros_commersoni','Hypsignathus_monstrosus','Natalus_stramineus','Nycticeius_humeralis','Scotophilus_leucogaster','Mormoops_megalophylla','Epomops_franqueti','Rhinolophus_trifoliatus','Nanonycteris_veldkampii','Myopterus_daubentonii','Myonycteris_angolensis'}
rows=[]
for i,n in enumerate(d[2]):
 b=m.loc[n]; k1=resolve(n); k2=resolve(str(b.Genus)+'_'+str(b.Species))
 k=k1 or k2
 note=str(b.Notes);ab=str(b['anatomical aberrations'])
 qc=[]
 if k is None or (k1 and k2 and k1!=k2):qc.append('unmatched_or_conflicting_taxon')
 if b.Lifestage!='adult':qc.append('not_adult')
 if b.Handwing!='Yes':qc.append('handwing_not_verified')
 if n in severe:qc.append('source_notes_injury_or_major_artifact')
 if any(v in ab.lower() for v in ['digit','finger','phal','metacarp','handwing','thumb','radius']):qc.append('source_aberration')
 y=h[:,1,i];v=r[:,:,i]
 if np.any(np.diff(y[8:12])<-1e-9) or np.any(np.diff(y[15:18])<-1e-9):qc.append('nonmonotone')
 rad=np.linalg.norm(v[0]-v[13]);radalt=np.linalg.norm(v[:6].mean(0)-v[7:14].mean(0))
 row=dict(key=k,source_taxon=n,metadata_taxon=str(b.Genus)+'_'+str(b.Species),specimen=b.Name,morphosource=b.MorphoSource,life_stage=b.Lifestage,handwing=b.Handwing,notes=note,aberrations=ab,excluded=';'.join(qc),eligible=not qc,artifact_flag=any(x in note.lower() for x in ['radius','stitch','missing pixels','missing slices','outlier','wing','hand','digit','finger','phalan']),
           radius=rad,radius_alt=radalt,m3=y[8],fI3=y[9]-y[8],fII3=y[10]-y[9],fIII3=y[11]-y[10],d3partial=y[10],d3=y[11],m5=y[15],fI5=y[16]-y[15],fII5=y[17]-y[16],d5=y[17])
 row['p3partial']=row['fI3']+row['fII3'];row['p5']=row['fI5']+row['fII5']
 if not np.isfinite([rad,radalt,row['m3'],row['m5'],row['p5'],row['d3partial'],row['d3'],row['p3partial']]).all() or min(rad,radalt,row['m3'],row['m5'],row['p5'],row['d3partial'],row['d3'],row['p3partial'])<=0:
  row['eligible']=False;row['excluded']+=';nonpositive_required_measure'
 rows.append(row)
z=pd.DataFrame(rows)
assert np.allclose(z.d3,z.m3+z.fI3+z.fII3+z.fIII3) and np.allclose(z.d5,z.m5+z.fI5+z.fII5)
assert z[z.eligible].key.is_unique
z.to_csv(O/'ct_audit.csv',index=False)
print('CT audit',len(z),z.eligible.sum(),z.groupby('excluded').size().to_string())
