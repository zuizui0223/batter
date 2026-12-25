"""DB v1.1, keeping the original REML specification."""
from joint import *
def read(name):
 return pd.read_csv(HERE.parents[1]/'database/tables'/(name+'.csv.gz'))
a=read('forest_species').rename(columns=dict(panel='panel_id',upper_share='q'))
assert not a.duplicated(['panel_id','accepted_key']).any()
a=a[~a.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~a.panel_id.str.contains('A[+]:erasmy|A:Madre_Selva_2012')].copy()
assert a.landscape_id.nunique()==44
t=read('traits').set_index('accepted_key')
t['fam']=read('species').set_index('accepted_key').family
t['basis']=read('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
t['lr']=np.log(t.digit3_over_digit5.where(t.basis=='used in the synthesis'))
t['lb']=-np.log(t.call_bandwidth_khz)
t['mass']=np.log(t.mass_g)
t['guild']=t.foraging_group
assert not np.isinf(t[cols].values).any()
# Use the analysis names for the phylogeny, one per accepted key.
aliases=a.groupby('accepted_key').analysis_name.unique().map(lambda xs:next((x for x in sorted(xs) if x in names),sorted(xs)[0]))
assert aliases.is_unique
a['taxon_key']=a.accepted_key.map(aliases)
a=a.join(t,on='accepted_key')
a['O']=a.landscape_id.map(E)
a['share']=a.value_kind.str.startswith('share')
a['hdc']=a.fam.isin(['Rhinolophidae','Hipposideridae'])|a.accepted_key.isin(['pteronotus_parnellii','pteronotus_alitonus','pteronotus_rubiginosus'])
if __name__=='__main__':
 a=a[~a.hdc]
 for label,g in [('capture',a[a.method=='capture']),('phyllo',a[(a.method=='capture')&(a.fam=='Phyllostomidae')]),('audio',a[(a.method=='acoustic')&(a.diet_invertebrate_pct>=90)&~a.hdc])]:
  for f,h in g.groupby('landscape_id'):
   c=h.dropna(subset=cols)
   audits.append([label,f,len(h),len(c),int(c.groupby('panel_id').size().max()>=3),h.share.all(),h.O.notna().all()])
  fit(g,label,'base')
  fit(g,label,'guild')
  fit(g[g.share],label,'shares_only')
  fit(g[g.share],label,'env')
  fit(g[g.landscape_id!='Tolima'],label,'noTolima')
  fit(g[g.guild==('aerial' if label=='audio' else 'fruit')],label,'dominant_guild')
 pd.DataFrame(rows).to_csv(H/'current.csv',index=False)
 pd.DataFrame(audits,columns=['group','forest','rows','complete','eligible','share','cover']).to_csv(H/'current_coverage.csv',index=False)
