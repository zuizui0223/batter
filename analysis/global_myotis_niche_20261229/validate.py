from pathlib import Path
import json,pandas as pd,numpy as np
O=Path(__file__).parent/'outputs'
s=json.loads((O/'summary.json').read_text())
assert s['global_myotis_species']==139 and s['primary_digit_pairs']==22
assert s['asian_individual_rows']==55 and s['flagged_bhutan']==4
assert s['vertical_profiles']==59 and s['vertical_landscapes']==22 and s['vertical_species']==18
assert s['all_three_axis_matched_species']==7
assert s['swiss_plots']==33 and s['swiss_plot_years']==66 and s['species_identified_new_swiss']==0
v=pd.read_csv(O/'vertical_species_panel.csv')
assert not v.duplicated(['unit','accepted_key']).any()
assert v.upper_share.between(0,1).all()
r=pd.read_csv(O/'rank_summary.csv').set_index('min_n')
assert (r.same+r.opposite==r.comparisons).all()
assert r.loc[5,'same']==13 and r.loc[5,'opposite']==3
d=pd.read_csv(O/'vertical_species_deletion.csv')
assert d.query("panel == 'Europe' and min_n == 5 and term == 'digit3_mm'").beta.max()<0
assert pd.read_csv(O/'full_digit_candidate.csv').primary.eq(False).all()
assert pd.read_csv(O/'matched_axis_gate.csv').all_three.sum()==7
assert pd.read_csv(O/'swiss_sre_plot_year.csv').shape[0]==66
print('PASS: source separation, panel keys, rank counts, joint coverage, sensitivity and Swiss plot count')
