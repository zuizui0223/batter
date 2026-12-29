"""Scenario and plant phylogeny sensitivity; no response-driven tuning."""
from pathlib import Path
import re,numpy as np,pandas as pd
from scipy.stats import rankdata,t
from scipy.special import ndtr
P=Path(__file__).resolve().parent;B=P.parent;O=P/'outputs';I=P/'inputs'
# Parse the source Newick with branch lengths, no dependency or invented taxonomy.
tokens=re.findall(r'[^(),:;\s]+|[(),:;]',(I/'time.tree.correct.names2.phy').read_text());j=0;tips={}
def parse():
 global j
 children=[]
 if tokens[j]=='(':
  j+=1;children.append(parse())
  while tokens[j]==',':j+=1;children.append(parse())
  assert tokens[j]==')';j+=1;name=None
 else:name=tokens[j];j+=1
 length=0
 if tokens[j]==':':j+=1;length=float(tokens[j]);j+=1
 return (name,length,children)
root=parse();assert tokens[j]==';'
def paths(n,path,d):
 name,l,ch=n;d+=l;path=path+[(id(n),d)]
 if name:tips[name]=dict(path)
 else:
  for c in ch:paths(c,path,d)
paths(root,[],0.)
x=pd.read_csv(O/'piper_public_match.csv');x=x.dropna(subset=['abundance_salazar']).copy()
x['mean_share']=x[['Carollia_sowelli','Carollia_castanea','Carollia_perspicillata']].mean(axis=1)
x['heptanol_present']=x['2-Heptanol'].gt(0).astype(float)
n=len(x);assert set(x.Species)<=set(tips)
C=np.array([[max((p for a,p in tips[s].items() if a in tips[u]),default=0) for u in x.Species] for s in x.Species]);C=C/np.sqrt(np.outer(np.diag(C),np.diag(C)))
res=[]
for lam in [0,.5,1]:
 for pred in ['num_vocs','shannon','total_emission','heptanol_present']:
  y=rankdata(x.mean_share);a=rankdata(x.abundance_salazar);b=rankdata(x[pred]);a=(a-a.mean())/a.std();b=(b-b.mean())/b.std();y=(y-y.mean())/y.std()
  Z=np.c_[np.ones(n),a,b];cov=(1-lam)*np.eye(n)+lam*C
  Q=np.linalg.solve(cov,Z);XX=Z.T@Q;beta=np.linalg.solve(XX,Q.T@y);e=y-Z@beta;df=n-Z.shape[1];var=(e@np.linalg.solve(cov,e))/df;se=np.sqrt(np.diag(np.linalg.inv(XX))*var)
  res.append(dict(lambda_fixed=lam,trait=pred,n=n,beta=beta[2],se=se[2],ci_lo=beta[2]-t.ppf(.975,df)*se[2],ci_hi=beta[2]+t.ppf(.975,df)*se[2],p=2*t.sf(abs(beta[2]/se[2]),df)))
r=pd.DataFrame(res);r.to_csv(O/'piper_phylogenetic_sensitivity.csv',index=False)
# Re-run same-resource stage geometry under fixed source-level, threshold, mixture and wing scenarios.
# Same physical definitions as analyze.py, copied here to keep execution separate.
def alpha(f,temp=25,rh=70):
 f=np.asarray(f)*1e3;T=temp+273.15;T0=293.15;h=rh*10**(-6.8346*(273.16/T)**1.261+4.6151)
 o=24+4.04e4*h*(.02+h)/(.391+h);n=(T/T0)**(-.5)*(9+280*h*np.exp(-4.17*((T/T0)**(-1/3)-1)))
 return 8.686*f*f*(1.84e-11*(T/T0)**.5+(T/T0)**(-2.5)*(.01275*np.exp(-2239.1/T)/(o+f*f/o)+.1068*np.exp(-3352/T)/(n+f*f/n)))
def range_m(f,ts,sl,thr):
 lo=np.full(np.shape(ts),.001);hi=np.full(np.shape(ts),100.)
 a=alpha(f)
 for _ in range(45):
  r=(lo+hi)/2;sig=sl+ts-20-40*np.log10(r)-2*a*r;lo=np.where(sig>=thr,r,lo);hi=np.where(sig>=thr,hi,r)
 return (lo+hi)/2
def cdf(z,h,s):return np.zeros_like(h) if z<=0 else ndtr((np.log(z)-np.log(h))/s)
V=B/'forest31_stage_v3';Q=B/'forest31_3dsdm_v1';M=B/'forest31_macro_bridge_v1'
traits=pd.read_csv(V/'outputs/global_stage_traits.csv.gz').set_index('bat_key')
reg=pd.read_csv(O/'fruit_same_resource_registry.csv').query("panel=='presence_union_15km' and reason=='ok'")
R=pd.read_csv(Q/'inputs/fruit_resource_candidates.csv.gz').query("resource_panel=='presence_union_15km'")
E=pd.read_csv(M/'inputs/gedi_profiles.csv').query("support=='5km' and eligible").set_index('forest')
S=pd.read_csv(Q/'outputs/fruit_resource_support.csv').query("panel=='presence_union_15km' and mode=='stature' and eligible").set_index('forest')
sc=[('central',95,20,.5,1),('acoustic_only',95,20,1,1),('strong_sound',105,10,.5,1),('weak_sound',90,40,.5,1),('high_threshold',95,70,.5,1),('weak_wing',95,20,.5,.5),('strong_wing',95,20,.5,2),('very_strong_wing',95,20,.5,5)]
rows=[]
for f,z0 in reg.groupby('forest'):
 z=R[R.forest.eq(f)].dropna(subset=['log_stature','h','sigma','weight']);h=.8*z.h.to_numpy();sg=z.sigma.to_numpy();w=z.weight.to_numpy();rh=S.loc[f,'rh99'];cut=rh/2
 edges=np.unique(np.r_[np.arange(0,31,5),cut]);edges=edges[edges<=30];upper=edges[:-1]>=cut-1e-9;raw=np.diff(np.stack([cdf(a,h,sg) for a in edges]),axis=0)*w
 mid=(edges[:-1]+edges[1:])/2;dens=E.loc[f,['p'+str(i) for i in range(6)]].to_numpy(float)[np.floor(mid/5).astype(int)]
 width=z.fruit_width_mm.to_numpy();ts=np.clip(-20+40*np.log10(np.where(np.isfinite(width)&(width>0),width,20)/20),-50,5)
 for bat in z0.bat_key:
  a=traits.loc[bat]
  for lab,sl,th,frac,k in sc:
   r0=range_m(a.peak,ts,sl,th if not np.isfinite(a.abr_at_peak_db) else a.abr_at_peak_db)
   re=r0[None,:]/(1+dens[:,None]*r0[None,:]);d=(1-frac)+frac*re**2/(1+re**2);c=np.exp(-k*a.clearance_m*dens);v=(raw*d*c[:,None]).sum(1)
   rows.append(dict(forest=f,bat_key=bat,scenario=lab,upper=v[upper].sum()/v.sum()))
r=pd.DataFrame(rows);r.to_csv(O/'same_resource_sensitivity.csv.gz',index=False,compression={'method':'gzip','mtime':0})
base=pd.read_csv(O/'same_resource_observed_species_pairs.csv.gz').query("panel=='presence_union_15km' and arm=='joint'")[['forest','bat_a','bat_b','observed_gap','modeled_gap']]
a=r.merge(base,left_on=['forest','bat_key'],right_on=['forest','bat_a']).drop(columns='bat_key').rename(columns={'upper':'upper_a'})
z=a.merge(r,left_on=['forest','bat_b','scenario'],right_on=['forest','bat_key','scenario']).rename(columns={'upper':'upper_b'})
z['gap']=z.upper_a-z.upper_b
assert np.allclose(z.query("scenario=='central'").gap,z.query("scenario=='central'").modeled_gap)
out=[]
for sc,g in z.groupby('scenario'):
 out.append(dict(scenario=sc,pairs=len(g),forests=g.forest.nunique(),median_abs_gap=np.median(abs(g.gap)),median_observed_gap=np.median(abs(g.observed_gap)),agree_nonzero=np.mean(g.loc[g.observed_gap.ne(0),'gap']*g.loc[g.observed_gap.ne(0),'observed_gap']>0)))
pd.DataFrame(out).to_csv(O/'same_resource_scenario_sensitivity.csv',index=False)
# Forest-level median gaps for actual diet vs same resource/traits on exact common pairs.
m=pd.read_csv(O/'same_pairs_diet_vs_trait.csv');f=m.groupby('forest').agg(pairs=('bat_a','size'),obs_med=('observed_gap',lambda x:np.median(abs(x))),diet_med=('documented_diet_gap',lambda x:np.median(abs(x))),trait_med=('trait_only_gap',lambda x:np.median(abs(x)))).reset_index()
f.to_csv(O/'matched_forest_gap_medians.csv',index=False)
print(pd.read_csv(O/'piper_phylogenetic_sensitivity.csv').to_string(index=False))
print(pd.DataFrame(out).to_string(index=False));print('median of forest medians',f[['obs_med','diet_med','trait_med']].median().to_dict())
