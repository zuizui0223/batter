from pathlib import Path
import pandas as pd, numpy as np, hashlib
P=Path(__file__).resolve().parent
R=P.parents[1]
for line in (P/'PARENT_SHA256SUMS').read_text().splitlines():
 h,f=line.split('  ',1)
 assert hashlib.sha256((R/f).read_bytes()).hexdigest()==h,f
def rd(n): return pd.read_csv(P/n)
a=rd('primary_network_profiles.csv');p=rd('primary_diet_pairs.csv.gz');s=rd('diet_null_summary.csv');x=s[(s.panel=='primary')&(s['null']=='network')&(s.scope=='all')].iloc[0]
assert (len(a),a.network.nunique(),a.bat.nunique(),len(p),p.bat.nunique())==(136,36,21,1026,18)
assert (a.known>=3).all() and (a.coverage>=.7).all() and a.groupby('network').size().min()>=2
assert (p.km>=25).all() and (a.bat.iloc[p.i].to_numpy()==p.bat.to_numpy()).all() and (a.bat.iloc[p.j].to_numpy()==p.bat.to_numpy()).all()
assert np.allclose([x.observed_tax,x.observed_func],p.groupby('bat')[['tax_sep','func_sep']].mean().mean().to_numpy())
assert np.isclose(x.func_reduction,1-x.observed_func/x.null_func) and np.isclose(x.p_func_lower,.018)
v=rd('vertical_profiles.csv');d=rd('vertical_pair_stability.csv')
assert (len(v),v.forest.nunique(),v.bat.nunique(),v.n.sum(),len(d))==(181,21,44,9870,192)
assert np.isclose(d.same_direction_fraction.mean(),.6878376831501832)
assert sum(d.same_direction_fraction==1)==103 and np.isclose(d.mean_abs_gap_change.median(),.2318640387102612)
z=rd('local_within_bat_changes.csv');z=z[z.panel=='known_effort']
assert len(z)==4 and z.bat.nunique()==2 and ((z.delta_tree_share*z.delta_upper_share)>0).sum()==3
c=rd('within_network_genus_contrasts.csv').iloc[0]
assert (c.genus1,c.genus2,c.networks,c.positive)==('artibeus','carollia',24,23)
j=rd('paired_function_vs_tax_contrast.csv').iloc[0];n=rd('joint_null_draws.csv.gz')
assert len(n)==4999 and np.isclose(j.difference,(1-j.observed_func/n.function.mean())-(1-j.observed_tax/n.tax.mean()))
print('PASS: parent checksums, primary panel identities and estimates, vertical panel, matched comparisons, genus contrast, joint permutation contrast')
