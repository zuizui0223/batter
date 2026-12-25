"""Sensitivity to newly recovered BDFFP data and acoustic trait sources."""
from current import *
A=pd.read_csv(HERE.parent/'new_sources_v1/inputs/amazon_points.csv')
P=A[A.panel.str.contains('primary forest')].dropna(subset=['accepted_key'])
C=P.groupby(['accepted_key','layer_rank'])[['count','count_lo']].sum().unstack(fill_value=0)
c=C['count'].rename(columns={0:'lower',1:'upper'})
b=C['count_lo'].rename(columns={0:'lower',1:'upper'})
g=a[(a.landscape_id=='BDFFP')&(a.method=='acoustic')].set_index('accepted_key')
assert np.allclose(c.loc[g.index].sum(1),g.records)
assert np.allclose(c.loc[g.index].upper/g.records,g.q)
def dedup(d):
 d=d.copy()
 j=(d.landscape_id=='BDFFP')&(d.method=='acoustic')
 d.loc[j,'q']=d.loc[j,'accepted_key'].map(b.upper/b.sum(1))
 d.loc[j,'records']=d.loc[j,'accepted_key'].map(b.sum(1))
 return d
if __name__=='__main__':
 rec=a[(a.method=='acoustic')&(a.diet_invertebrate_pct>=90)&~a.hdc]
 EB=pd.read_csv(HERE.parent/'new_sources_v1/inputs/eurobatrait.csv')
 eb=-np.log(EB[EB.trait=='call_bandwidth_khz'].groupby('accepted_key').value.median())
 for label,d in [('nominal',rec),('dedup',dedup(rec)),('dedup_EuroBaTrait_first',dedup(rec).assign(lb=lambda z:z.accepted_key.map(eb).fillna(z.lb)))]:
  for mode in ['base','guild','env']:fit(d,label,mode)
 # Compare peak and bandwidth on the identical set of species.
 d=dedup(rec).dropna(subset=['lb','peak_frequency_khz','lr','mass'])
 fit(d,'matched_band','base')
 fit(d.assign(lb=-np.log(d.peak_frequency_khz)),'matched_low_peak','base')
 pd.DataFrame(rows).to_csv(H/'v12_sensitivity.csv',index=False)
 C.to_csv(H/'bdffp_counts.csv')
