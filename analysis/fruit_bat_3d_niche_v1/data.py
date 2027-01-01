"""inputs: species, food, ranges on the 96 km grid, climate, heights"""
import os,sys,importlib.util as U; HERE=os.path.dirname(os.path.abspath(__file__)); sp_=U.spec_from_file_location('share',os.path.join(HERE,'../species_share_v1/run.py')); M=U.module_from_spec(sp_); sp_.loader.exec_module(M); S0=M.S.copy(); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE)
GEN=set('artibeus dermanura koopmania enchisthenes uroderma platyrrhinus vampyressa vampyriscus vampyrodes chiroderma mesophylla ectophylla sturnira carollia rhinophylla ametrida sphaeronycteris centurio pygoderma phyllops ardops ariteus stenoderma'.split())
DB='../../database/tables/'; t=pd.read_csv(DB+'traits.csv.gz').set_index('accepted_key'); nm=pd.read_csv(DB+'species_names.csv.gz').drop_duplicates('name_in_source').set_index('name_in_source').accepted_key
fd=t[t.index.str.split('_').str[0].isin(GEN)&(t.tree_fruit_records>=5)][['tree_fruit_share','tree_fruit_records']].copy(); mean_=fd.tree_fruit_share.mean(); fd['food']=(fd.tree_fruit_share*fd.tree_fruit_records+2*mean_)/(fd.tree_fruit_records+2)
c=pd.read_csv('../map3d_check/cells3d.csv.gz').set_index('id'); L=pd.read_csv('../map3d_check/lists.csv.gz').set_index('id').taxa; s=pd.read_csv('../map3d_check/species.csv.gz').set_index('taxon_id').species.str.lower().str.replace(' ','_').map(lambda k:nm.get(k,k))
cell=96486.27222222; ry=96514.95774648; x0,y0=-17367529.,7348382.; a_,e_=6378137.,.0818191908426215; k0=np.cos(np.radians(30))/np.sqrt(1-e_**2*np.sin(np.radians(30))**2); la=np.radians(np.linspace(-89,89,180001)); sn=np.sin(la); Yy=a_*(1-e_**2)*(sn/(1-e_**2*sn**2)-np.log((1-e_*sn)/(1+e_*sn))/(2*e_))/(2*k0)
c['lon']=np.degrees((x0+(c.col+.5)*cell)/(a_*k0)); c['lat']=np.degrees(np.interp(y0-(c.row+.5)*ry,Yy,la)); c['h']=(np.degrees(np.interp(y0-c.row*ry,Yy,la))-np.degrees(np.interp(y0-(c.row+1)*ry,Yy,la)))/2; w_=np.degrees(cell/(a_*k0))/2
def grid(b): g=np.fromfile(f'inputs/{b}.gri','<i2').reshape(192,186).astype(float); g[g==-32768]=np.nan; return g
lon=-125+.25+.5*np.arange(186); lat=40-.25-.5*np.arange(192)
def take(g):
    o=[]
    for x,y,h in zip(c.lon,c.lat,c.h): i=np.abs(lat-y)<=max(h,.26); j=np.abs(lon-x)<=max(w_,.26); v=g[np.ix_(i,j)] if i.any() and j.any() else np.array([np.nan]); o.append(np.nanmean(v) if np.isfinite(v).any() else np.nan)
    return np.array(o)
c=c[(c.lon>-124)&(c.lon<-33)&(c.lat>-55)&(c.lat<33)]
import warnings; warnings.simplefilter('ignore'); c['temp']=take(grid('bio1'))/10; c['rain']=take(grid('bio12')); c['dry']=take(grid('bio17')); c['range_t']=take(grid('bio7'))/10; c=c.dropna(subset=['temp','rain','dry','range_t'])
ids={k:set() for k in fd.index}
for i in c.index:
    for q in str(L.get(i,'')).replace(';',' ').split():
        k=s.get(int(q)) 
        if k in ids: ids[k].add(i)
sp=np.array(sorted(k for k in ids if len(ids[k])>=5)); Z=np.array([[i in ids[k] for k in sp] for i in c.index]); food=fd.food[sp].values
H=S0[(S0.method=='capture')&S0.key.isin(fd.index)&(S0.n>=1)].copy(); H['food']=H.key.map(fd.food)
def chol(k): return np.linalg.cholesky(cm.cov_of(np.array([back.get(x,x) for x in k]))+1e-6*np.eye(len(k)))
def nulls(v,k,n=9999,seed=1): g=np.random.default_rng(seed); b=g.standard_normal((n,len(v)))@chol(k).T; b=np.argsort(np.argsort(b,1),1); return v[np.array([g.permutation(len(v)) for _ in range(n)])],np.sort(v)[b]
def P2(o,z): m=z.mean(); return (1+(np.abs(z-m)>=abs(o-m)-1e-12).sum())/(len(z)+1)
