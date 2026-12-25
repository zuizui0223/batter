"""Sensitivity to frequency-dependent recording volume. No empirical site calibration."""
import pathlib,sys,ast,itertools
OUT=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent))
from current import *
OUT=pathlib.Path(__file__).resolve().parent
from scipy.optimize import brentq
terms=['lr','lb','peak','duration','mass']
W=pd.read_csv(OUT.parent/'acoustic_axes/local_inputs.csv').dropna(subset=terms+['q'])
# Reuse the fixed complete-case set from the previous analysis.
Eur=W[~W.landscape_id.str.startswith('Kili')].copy()
assert len(Eur)==29 and Eur.taxon_key.nunique()==19
R=lambda n:pd.read_csv(HERE.parent/('canopy_open_v2/inputs/'+n+'.csv'))
C=pd.read_csv(HERE.parent/'canopy_gap_v1/inputs/cells.csv')
AB=R('apennines_bats');AP=R('apennines_plots').set_index('plot')
mp=next(ast.literal_eval(n.value) for n in ast.parse((OUT.parent/'local.py').read_text()).body if isinstance(n,ast.Assign) and any(isinstance(k,ast.Name) and k.id=='mp' for k in n.targets))
AB['taxon_key']=AB.taxon_original.map(mp)
Y=AB.dropna(subset=['taxon_key']).assign(n=lambda a:a.ground+a.canopy).pivot(index='taxon_key',columns='plot',values='n')
# Air absorption in dB/m, ISO 9613-1 relaxation frequencies with h in mole percent.
def alpha(f,T=20,RH=70,p=101.325):
 f=np.asarray(f)*1000;tr=(T+273.15)/293.15;pr=p/101.325
 ps=10**(-6.8346*(273.16/(T+273.15))**1.261+4.6151)
 h=RH*ps/pr
 fo=pr*(24+4.04e4*h*(.02+h)/(.391+h))
 fn=pr*tr**(-.5)*(9+280*h*np.exp(-4.17*(tr**(-1/3)-1)))
 return 8.686*f*f*(1.84e-11/pr*np.sqrt(tr)+tr**(-2.5)*(.01275*np.exp(-2239.1/(T+273.15))/(fo+f*f/fo)+.1068*np.exp(-3352/(T+273.15))/(fn+f*f/fn)))
# Margin = source SPL at 0.1m minus microphone threshold in dB.
# One-way propagation; geometric loss plus air and additional vegetation loss.
def radius(atten,margin):
 atten,margin=np.broadcast_arrays(atten,margin)
 lo=np.full(atten.shape,.1);hi=np.full(atten.shape,100000.)
 for _ in range(60):
  mid=(lo+hi)/2
  v=20*np.log10(mid/.1)+atten*(mid-.1)
  ok=v<margin
  lo=np.where(ok,mid,lo);hi=np.where(ok,hi,mid)
 return (lo+hi)/2
def closed_loss(T,RH,margin,ratio):
 # Empirical anchor: radius in more open forest / radius in closed forest,
 # at 25kHz, not a directly measured loss in the study sites.
 a=alpha(25,T,RH);op=radius(a,margin);cl=op/ratio
 return (margin-20*np.log10(cl/.1))/(cl-.1)-a
def exposure(f,o,params):
 T,RH,margin,ratio,power,d,amplitude,kind=params
 f=np.asarray(f);o=np.asarray(o)
 mg=margin+amplitude*np.log2(25/f)
 a=alpha(f,T,RH)
 if kind=='empirical':
  # Patriquin's illustrative 25 kHz ratio, no significant habitat
  # difference at 40 kHz; use capped, linear taper in log frequency.
  taper=np.clip(np.log(40/f)/np.log(40/25),0,2)
  return np.exp(-d*np.log(ratio)*taper*(1-o))
 if kind.startswith('habitat_margin'):
  shift=float(kind.split(':')[1]) # closed source level / sensitivity dB relative to open
  extra=closed_loss(T,RH,margin,ratio)*(f/25)**power
  rr=radius(a+extra*(1-o),mg+shift*(1-o))
  return (rr/radius(a,mg))**d
 if kind.startswith('habitat_weather'):
  dt,dr=map(float,kind.split(':')[1:])
  aa=alpha(f,T+dt*(1-o),RH+dr*(1-o))
  extra=closed_loss(T,RH,margin,ratio)*(f/25)**power
  return (radius(aa+extra*(1-o),mg)/radius(a,mg))**d
 if kind=='geometry':
  return np.ones(np.broadcast(f,o).shape)
 extra=closed_loss(T,RH,margin,ratio)*(f/25)**power
 rr=radius(a+extra*(1-o),mg)
 op=radius(a,mg)
 return (rr/op)**d
def calc(params):
 w=Eur.copy()
 for l,g in w.groupby('landscape_id'):
  f=np.exp(-g.peak.values)
  keys=g.taxon_key
  if l=='Italy':
   op=AP.loc[Y.columns,'open'].values
   x=(op-op.min())/(op.max()-op.min())
   y=Y.loc[keys].values/exposure(f[:,None],x[None,:],params)
   u=pd.DataFrame(y).rank(axis=1).corrwith(pd.Series(op).rank(),axis=1).values
  else:
   h=C[(C.forest==l)&(C.height=='low')].groupby(['taxon_key','structure'])[['count','nights']].sum()
   v=(h['count']/h.nights).unstack().loc[keys]
   c=v.closed.values/exposure(f,0,params);o=v.gap.values/exposure(f,1,params)
   u=o/(o+c)
  w.loc[g.index,'q']=u
 assert np.isfinite(w.q).all()
 return w
def estimate(w,omit=None):
 if omit:w=w[w.landscape_id!=omit]
 w=w.sort_values(['landscape_id','taxon_key'])
 X=w.groupby('landscape_id')[terms+['q']].transform(lambda v:z(v.rank())).values
 Q=null_space(dm(w.landscape_id).T).T;A=Q@dm(w.taxon_key)
 b,C=reml(Q@X[:,:-1],Q@X[:,-1],[A@A.T,A@cov_of(sorted(w.taxon_key.unique()))@A.T])
 df=w.taxon_key.nunique()-len(terms)-1
 se=np.sqrt(C[2,2]);ci=tdist.ppf(.975,df)*se
 return [b[2],b[2]-ci,b[2]+ci,2*tdist.sf(abs(b[2]/se),df)]
P0=(20,70,80,1.,0,2,0,'physical')
base=calc(P0);assert np.allclose(base.q,Eur.q)
assert np.allclose(estimate(base),[.6529,.0279,1.278,.0419],atol=.0002)
assert np.allclose(exposure(np.array([25,40]),0,(20,70,80,1.12,0,2,0,'physical'))[0],1/1.12**2)
assert np.all(np.diff(alpha(np.array([20,25,40,60,80])))>0)
rows=[]
def go(label,p):
 w=calc(p);rows.append([label,*p,*estimate(w),*[estimate(w,l)[0] for l in sorted(w.landscape_id.unique())]])
# Reference calibration and wider grid of attenuation frequency-dependence,
# density dimensions, intensity and openness contrast.
go('air_only',P0)
for ratio in [1.12,1.25,1.5,2.0,3.0]:
 for power,d in itertools.product([-1,0,1,2],[1,2,3]):
  go('grid',(20,70,80,ratio,power,d,0,'physical'))
for ratio,d in itertools.product([1.12,1.25,1.5,2.0,3.0],[1,2,3]):
 go('empirical_taper',(20,70,80,ratio,0,d,0,'empirical'))
for T,RH,m,amp,power in itertools.product([10,30],[40,90],[60,100],[-10,0,10],[-1,0,1,2]):
 go('weather_margin',(T,RH,m,1.5,power,2,amp,'physical'))
for ratio in np.linspace(1,3,81):
 go('tipping_empirical',(20,70,80,ratio,0,3,0,'empirical'))
 go('tipping_constant',(20,70,80,ratio,0,3,0,'physical'))
for ratio,shift,power,d in itertools.product([1.12,1.5],[ -12,-6,6,12],[-1,0,1],[2,3]):
 go('habitat_margin',(20,70,80,ratio,power,d,0,'habitat_margin:'+str(shift)))
for ratio,dt,dr,power in itertools.product([1,1.12,1.5],[-5,5],[-20,20],[-1,0,1]):
 go('habitat_weather',(20,70,80,ratio,power,2,0,'habitat_weather:'+str(dt)+':'+str(dr)))
cols=['scenario','temp','rh','margin','ratio25','clutter_power','dimension','amplitude_per_octave','kind','b','lo','hi','p','omit_Aargau','omit_Belarus','omit_Italy']
r=pd.DataFrame(rows,columns=cols);r.to_csv(OUT/'scenarios.csv',index=False)
rr=[]
for f in [20,25,40,60,80]:
 a=alpha(f);rr.append([f,a,float(radius(a,80)),float(radius(a+closed_loss(20,70,80,1.12),80)),float(radius(a+closed_loss(20,70,80,1.5),80))])
pd.DataFrame(rr,columns=['khz','air_db_m','radius_open_m','radius_closed_anchor_m','radius_closed_stress_m']).to_csv(OUT/'radii.csv',index=False)
for label,p in [('air_only',P0),('anchor_empirical',(20,70,80,1.12,0,3,0,'empirical')),('anchor_physical',(20,70,80,1.12,0,3,0,'physical')),('stress',(20,70,80,1.5,0,3,0,'physical'))]:
 w=calc(p);w['scenario']=label;w['q_original']=Eur.q
 w['frequency_khz']=np.exp(-w.peak);pd.DataFrame(w).to_csv(OUT/(label+'_species.csv'),index=False)
print(r.groupby('scenario').b.agg(['min','median','max','count']))
print(r.groupby(['scenario','ratio25']).agg(min_b=('b','min'),max_b=('b','max'),positive=('b',lambda x:(x>0).mean()),sig=('lo',lambda x:(x>0).mean())).loc[['grid','empirical_taper']])

# Complementary unranked log-rate contrast; half-record stabilizer at zeros
# before effort correction. Italy: semi-log activity slope across the observed
# range of openness; units differ from rank model, baseline held constant.
def log_response(params,pc=.5):
 w=Eur.copy()
 for l,g in w.groupby('landscape_id'):
  f=np.exp(-g.peak.values);keys=g.taxon_key
  if l=='Italy':
   op=AP.loc[Y.columns,'open'].values
   x=(op-op.min())/(op.max()-op.min());xc=x-x.mean()
   u=(np.log(Y.loc[keys].values+pc)-np.log(exposure(f[:,None],x[None,:],params)))@xc/(xc@xc)
  else:
   h=C[(C.forest==l)&(C.height=='low')].groupby(['taxon_key','structure'])[['count','nights']].sum()
   v=((h['count']+pc)/h.nights).unstack().loc[keys]
   u=np.log(v.gap.values/v.closed.values)-np.log(exposure(f,1,params)/exposure(f,0,params))
  w.loc[g.index,'q']=u
 assert np.isfinite(w.q).all()
 return w
def logfit(w):
 w=w.sort_values(['landscape_id','taxon_key'])
 X=w.groupby('landscape_id')[terms].transform(lambda v:z(v.rank())).values
 Q=null_space(dm(w.landscape_id).T).T;A=Q@dm(w.taxon_key)
 b,C=reml(Q@X,Q@w.q.values,[A@A.T,A@cov_of(sorted(w.taxon_key.unique()))@A.T])
 df=w.taxon_key.nunique()-len(terms)-1;se=np.sqrt(C[2,2]);ci=tdist.ppf(.975,df)*se
 return [b[2],b[2]-ci,b[2]+ci,2*tdist.sf(abs(b[2]/se),df)]
logs=[]
for kind,ratio,dim in itertools.product(['empirical','physical'],[1,1.12,1.25,1.5,2,3,4,6,10],[2,3]):
 for pc in [.5,1.0]:
  p=(20,70,80,ratio,0,dim,0,kind)
  logs.append([kind,ratio,dim,pc,*logfit(log_response(p,pc))])
pd.DataFrame(logs,columns=['kind','ratio25','dimension','pseudocount','b','lo','hi','p']).to_csv(OUT/'log_rate.csv',index=False)
# Repeated same holdout comparison as acoustic_axes, on corrected data.
cv=[]
for label,p in [('air_only',P0),('anchor_empirical',(20,70,80,1.12,0,3,0,'empirical')),('anchor_physical',(20,70,80,1.12,0,3,0,'physical')),('stress',(20,70,80,1.5,0,3,0,'physical'))]:
 w=calc(p)
 d=w.groupby('landscape_id')[terms+['q']].transform(lambda v:z(v.rank())).values
 for region in sorted(w.landscape_id.unique()):
  train=(w.landscape_id!=region).values;test=~train
  # Each source region receives equal weight.
  weights=1/np.sqrt(w.landscape_id.map(w.landscape_id.value_counts()).values)
  for model,j in [('bone_mass',[0,4]),('bone_mass_peak',[0,4,2]),('all',[0,1,2,3,4]),('all_except_peak',[0,1,3,4])]:
   X=d[:,j];b=np.linalg.lstsq(X[train]*weights[train,None],d[train,-1]*weights[train],rcond=None)[0]
   cv.append([label,region,model,np.mean((d[test,-1]-X[test]@b)**2)])
pd.DataFrame(cv,columns=['scenario','held','model','mse']).to_csv(OUT/'transfer.csv',index=False)
