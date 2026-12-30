"""python3 bones2.py : phylogenetic regression, the species of the forest analysis, one figure (added after the result)"""
import io,contextlib; src=open('bats_only.py').read()
with contextlib.redirect_stdout(io.StringIO()): exec(src.split("for nm,D in(('all',s)")[0])
from scipy.optimize import minimize_scalar; from scipy.stats import t as TD
d=s.dropna(subset=['finger','mass']).copy(); d['new']=(d.family=='Phyllostomidae').astype(float)
def pgls(d,c):
    C0=cm.cov_of(np.array([back.get(k,k) for k in d.index])); C0=C0/np.diag(C0).mean(); y=d.value.values; X=np.c_[np.ones(len(d)),d[c].values]; n,k=X.shape
    def f(l,full=False):
        V_=l*C0+(1-l)*np.diag(np.diag(C0)); W=np.linalg.inv(V_+1e-8*np.eye(n)); A=X.T@W@X; b=np.linalg.solve(A,X.T@W@y); e=y-X@b; s2=(e@W@e)/(n-k); ll=-.5*((n-k)*np.log(s2)+np.linalg.slogdet(V_)[1]+np.linalg.slogdet(A)[1]); return (b,np.sqrt(np.diag(np.linalg.inv(A))*s2)) if full else -ll
    l=minimize_scalar(f,bounds=(0,1),method='bounded').x; b,e=f(l,True); return l,b[1:],e[1:],2*TD.sf(abs(b[1:]/e[1:]),n-k)
for nm,D,c in(('both families',d,['finger','new']),('both + mass',d,['finger','new','mass']),('Phyllostomidae',d[d.new==1],['finger','mass']),('Pteropodidae',d[d.new==0],['finger','mass']),('both, 3+ plants',d[d.plants>=3],['finger','new','mass'])):
    l,b,e,p=pgls(D,c); print(nm,'n',len(D),'lambda %.2f'%l,' '.join(f'{a} {x:+.2f} ({y:.2f}) P {z:.4f}' for a,x,y,z in zip(c,b,e,p)))
g=pd.read_csv('inputs/food_plant_height.csv').set_index('bat_key').plant_height; j=pd.concat([s.value,g.rename('g'),s.finger,s.family],axis=1).dropna(subset=['value','g']); print('study-mean value vs link-based value',len(j),'r',round(np.corrcoef(j.value,j.g)[0,1],2)); j=j.dropna()
for f,q in j.groupby('family'): print('  finger vs link-based value',f,len(q),round(float((rk(q.finger)*rk(q.g)).mean()),2),'| study-mean, same species',round(float((rk(q.finger)*rk(q.value)).mean()),2))
r=pd.read_csv('../three_factors_v1/inputs/resource_potential_profiles.csv.gz'); print(list(r.columns)[:12])
br=pd.read_csv('../three_factors_v1/inputs/forest_species_bridge.csv.gz'); f=br[(br.guild=='fruit')&(br.method=='capture')].drop_duplicates('bat_key').set_index('bat_key').plant_height.rename('bridge'); q=s.join(f,how='inner').dropna(subset=['finger','bridge'])
print('\nspecies of the forest analysis:',len(q),'| finger vs bridge value %.2f | vs study-mean value %.2f | bridge vs study-mean %.2f'%tuple(float((rk(a)*rk(b)).mean()) for a,b in((q.finger,q.bridge),(q.finger,q.value),(q.bridge,q.value)))); print(q.assign(ratio=np.exp(q.finger).round(3),bridge_m=np.exp(q.bridge).round(1),mean_m=np.exp(q.value).round(1))[['family','ratio','bridge_m','mean_m','plants']].sort_values('ratio').to_string())
u=s[(s.family=='Phyllostomidae')].dropna(subset=['finger']); o=u[~u.index.isin(q.index)]; print('other leaf-nosed species: %d, rho %.2f'%(len(o),float((rk(o.finger)*rk(o.value)).mean())))
P=rho(s[s.plants>=2],'finger'); print('2+ plants',P)
