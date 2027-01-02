import pandas as pd,numpy as np
from scipy.stats import rankdata
rng=np.random.default_rng(200201)
i=pd.read_csv('inventories.csv')
a=pd.read_csv('../inputs/sites.csv').set_index('forest')
i=i.join(a,on='forest',rsuffix='_bat')
i['km']=111.2*np.hypot(i.lat-i.lat_bat,(i.lon-i.lon_bat)*np.cos(np.deg2rad(i.lat_bat)))
t=i.groupby('forest').agg(S=('S','mean'),minS=('S','min'),maxS=('S','max'),ha=('ha','first'),dbh=('dbh_cm','first'),scope=('scope','first'),km=('km','first'))
b=pd.read_csv('panels.csv')
c=pd.read_csv('canopy.csv').rename(columns={'cluster':'forest'})
f=a.join(b.groupby('forest').mean()).join(c.query('radius==5').set_index('forest')).join(t)
assert len(f)==31 and f.sep.notna().all()
f.to_csv('forest31.csv',float_format='%.7g')
print(len(t),f.shots.sum(),f.sep_both.notna().sum())
print(f.dropna(subset=['S'])[['sep','S','km','layers']].round(3))
out=[]
def test(df,label,y,xs,ctrl=[]):
 g=df[[y]+xs+ctrl].dropna()
 n=len(g)
 if n<4:return
 def fit(v):
  z=rankdata(v,axis=0); z=(z-z.mean(0))/np.where(z.std(0)>0,z.std(0),1.)
  return np.linalg.lstsq(z[:,1:],z[:,0],rcond=None)[0]
 v=g.to_numpy(); B=fit(v); loo=np.array([fit(np.delete(v,k,axis=0)) for k in range(n)])
 for j,x in enumerate(xs):
  z=rankdata(v,axis=0);H=np.column_stack([np.ones(n),np.delete(z[:,1:],j,axis=1)])
  R=np.eye(n)-H@np.linalg.pinv(H);u=R@z[:,j+1];w=R@z[:,0]
  rho=u@w/np.linalg.norm(u)/np.linalg.norm(w)
  p=R@w[rng.random((9999,n)).argsort(1)].T
  prob=(1+np.sum(np.abs(u@p/np.linalg.norm(u)/np.linalg.norm(p,axis=0))>=abs(rho)-1e-10))/10000
  out.append([label,y,x,n,B[j],rho,prob,loo[:,j].min(),loo[:,j].max()])
for x in ['layers','mosaic','height','middle','gap','age_phy','wing_wing','sound_sound','n']:
 test(f,'marginal',{'age_phy':'sep_phy','wing_wing':'sep_wing','sound_sound':'sep_sound'}.get(x,'sep'),[x])
for label,g in [('all',f),('net',b[b.mic==0].set_index('forest').join(f[['layers','mosaic']])),('min5',f[f.n_both>=5]),('2km',f.drop(columns=['layers','mosaic']).join(c.query('radius==2').set_index('forest')[['layers','mosaic']]))]:
 controls=['n_both']+(['mic'] if label!='net' else [])
 for xs in [['sound_both','wing_both'],['sound_both','wing_both','layers','mosaic']]:
  test(g,label+str(len(xs)),'sep_both',xs,controls+['age_both'])
for label,scopes in [('woody1',['tree1','woody','regional']),('trees_area',['tree1','tree']),('expanded',['tree1','woody','tree','regional'])]:
 g=f[f.scope.isin(scopes)]
 for y in ['sep','layers','mosaic','sound_sound','wing_wing']:
  test(g,label,y,['S'],[] if label=='woody1' else ['ha','dbh'])
for lab,j in [("spread","spread"),("centroid","centroid_sd"),("height","height")]:
 xs=["sound_both","wing_both","layers",j] if j!="height" else ["sound_both","wing_both","height","mosaic"]
 test(f,lab,"sep_both",xs,["n_both","mic","age_both"])
h=f.dropna(subset=["sep_both","layers"])
for j in ["sound_both","wing_both","age_both","mosaic","layers"]:test(h,"common20","sep_both",[j])
for j in ["sound_both","wing_both","age_both"]:test(f,"common26","sep_both",[j])
for j in ["spread","centroid_sd","height"]:test(f[f.scope.isin(["tree1","tree","woody","regional"])],"eco",j,["S"],["ha","dbh"])
test(h,"withoutGEDI20","sep_both",["sound_both","wing_both"],["n_both","mic","age_both"])
for x in ["layers","mosaic","sep"]:
 test(f[f.scope.isin(["tree1","woody","tree"])],"local9",x,["S"],["ha","dbh"])
q=f.dropna(subset=["S","ha","dbh","sep_both","layers"])
for x in ["S","layers","mosaic","sound_both","wing_both","age_both"]:test(q,"same8","sep_both",[x])
test(q,"area8","sep_both",["S"],["ha","dbh"])
o=pd.DataFrame(out,columns=['model','response','term','N','rank_beta','partial_r','p','loo_min_beta','loo_max_beta'])
from scipy.stats import false_discovery_control
o["BH_model"]=o.groupby("model").p.transform(lambda p:false_discovery_control(p.to_numpy()))
o["BH_grid"]=false_discovery_control(o.p.to_numpy())
o.to_csv('results.csv',index=False,float_format='%.6g')
print(o.round(3).to_string(index=False))
