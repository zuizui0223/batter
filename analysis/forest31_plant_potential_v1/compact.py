import pandas as pd, numpy as np, re, json, hashlib, shutil
from pathlib import Path
I=Path(__file__).parent/'inputs';R=Path('artifacts/forest31_plant/raw');B=Path('artifacts/forest31_plant/full_inputs');B.mkdir(exist_ok=True)
for x in I.glob('*'):shutil.copy2(x,B/x.name)
def read(n):return pd.read_csv(I/n,low_memory=False)
def save(d,n):d.to_csv(I/n,index=False,compression={'method':'gzip','mtime':0} if n.endswith('.gz') else None)
def bn(x):
 m=re.match(r'^([a-z][a-z-]*)\s+([a-z][a-z-]*)(?:\s|$|\()',str(x).lower().strip().replace('_',' '))
 if not m or m[2] in ['sp','spp','cf','aff','indet','unknown','species','hybrid','var','subsp']:return None
 return m[1]+' '+m[2]
oc=read('flora_occurrence_names.csv.gz');sp=read('splot_near_reference_species.csv.gz');st=read('named_tree_stems.csv.gz')
mo=read('morro_1990_vertical_stems.csv');ca=read('carlos_2001_dominant_stems.csv')
sl=pd.read_csv(Path(__file__).parent.parent/'forest31_resource_shift_v1/inputs/salto_vegetation_strata.csv')
plants=set(pd.concat([oc.plant,sp.plant,st.plant,mo.plant_original.map(bn),ca.plant_original.map(bn),sl.plant.map(bn)]).dropna())
acq=dict(global_sPlot_plots=95104,global_Tallo_trees=498838,global_GIFT_taxon_ids=335720,regional_occurrence_rows_full=len(oc),regional_occurrence_matched_names_rows=int(oc.plant.notna().sum()),regional_occurrence_forests=oc.forest.nunique(),regional_occurrence_plant_taxa=oc.plant.nunique(),regional_occurrence_receipts=read('flora_source_receipts.csv').groupby('source').size().to_dict(),sPlot_selected_plot_forest_rows=len(read('splot_near_reference_plots.csv')),sPlot_selected_species_rows=len(sp),named_tree_stems=len(st),named_stems_by_forest=st.groupby('forest').size().to_dict(),morro_stems=int(mo[['lower','middle','upper']].sum().sum()),matched_composition_plant_taxa=len(plants),global_reference={})
for n in ('gift_plant_traits.csv.gz','fleshy_species_evidence.csv','manu_crop_traits.csv','tallo_species_height.csv','tallo_allometry.csv','harvard_species_month.csv','harvard_species_state_month.csv'):
 d=read(n);z=d[d.plant.isin(plants)];acq['global_reference'][n]={'rows':len(d),'species':d.plant.nunique(),'matched_rows':len(z),'matched_species':z.plant.nunique()};save(z,n)
# exact source membership; raw scientific labels/record frequency archived outside repository with source hash
save(oc.dropna(subset=['plant'])[['forest','radius_km','source','plant']].drop_duplicates(),'flora_occurrence_names.csv.gz')
print('splot cols',sp.columns.tolist())
save(sp[['forest','PlotObservationID','distance_km','Location_uncertainty','Species','plant','Relative_cover']],'splot_near_reference_species.csv.gz')
rr=read('raw_receipts.csv')
for pattern in ['morro_50412.pdf','carlos*.pdf']:
 for x in sorted(R.glob(pattern)):
  rr.loc[len(rr)]=[x.name,x.stat().st_size,hashlib.sha256(x.read_bytes()).hexdigest()]
save(rr,'raw_receipts.csv')
(I/'acquisition_summary.json').write_text(json.dumps(acq,indent=2)+'\n')
print(json.dumps(acq,indent=2))
