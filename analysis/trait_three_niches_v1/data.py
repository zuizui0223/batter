"""species table: traits, climate niche (range means), food niche (diet), vertical niche (forest-adjusted height)"""
import os,sys,importlib.util as U; HERE=os.path.dirname(os.path.abspath(__file__)); sp_=U.spec_from_file_location('share',os.path.join(HERE,'../species_share_v1/run.py')); M=U.module_from_spec(sp_); sp_.loader.exec_module(M); S0=M.S.copy(); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE); import warnings; warnings.simplefilter('ignore')
DB='../../database/tables/'; t=pd.read_csv(DB+'traits.csv.gz').set_index('accepted_key'); fam=pd.read_csv(DB+'species.csv.gz').set_index('accepted_key').family; nm=pd.read_csv(DB+'species_names.csv.gz').drop_duplicates('name_in_source').set_index('name_in_source').accepted_key
c=pd.read_csv('../map3d_check/cells3d.csv.gz').set_index('id'); L=pd.read_csv('../map3d_check/lists.csv.gz').set_index('id').taxa; s=pd.read_csv('../map3d_check/species.csv.gz').set_index('taxon_id').species.str.lower().str.replace(' ','_').map(lambda k:nm.get(k,k))
cell=96486.27222222; ry=96514.95774648; x0,y0=-17367529.,7348382.; a_,e_=6378137.,.0818191908426215; k0=np.cos(np.radians(30))/np.sqrt(1-e_**2*np.sin(np.radians(30))**2); la=np.radians(np.linspace(-89,89,180001)); sn=np.sin(la); Yy=a_*(1-e_**2)*(sn/(1-e_**2*sn**2)-np.log((1-e_*sn)/(1+e_*sn))/(2*e_))/(2*k0)
c['lon']=np.degrees((x0+(c.col+.5)*cell)/(a_*k0)); c['lat']=np.degrees(np.interp(y0-(c.row+.5)*ry,Yy,la))
def grid(b): g=np.fromfile(f'inputs/{b}.gri','<f4').reshape(47,120).astype(float); g[g<-1e30]=np.nan; return g
gx=-180+1.5+3*np.arange(120); gy=83.500007823-1.5-3*np.arange(47)
def take(g):
    P=np.argwhere(np.isfinite(g)); o=[]
    for x,y in zip(c.lon,c.lat): d=np.hypot((gx[P[:,1]]-x)*np.cos(np.radians(y)),gy[P[:,0]]-y); i=np.argsort(d)[:4]; o.append(np.nan if d[i[0]]>4 else np.average(g[P[i,0],P[i,1]],weights=1/(d[i]+.3)**2))
    return np.array(o)
CL=['cold','rain','season']; c['cold'],c['rain'],c['season']=take(grid('bio11'))/10,np.sqrt(np.maximum(take(grid('bio12')),0)),take(grid('bio7'))/10
R={}
for i,q in L.items():
    for j in str(q).replace(';',' ').split(): R.setdefault(s.get(int(j)),[]).append(i)
R={k:[i for i in v if i in c.index] for k,v in R.items() if isinstance(k,str)}; D=pd.DataFrame({k:c.loc[v,CL+['lat']].mean() for k,v in R.items() if v}).T; D['cells']=[len(R[k]) for k in D.index]
for q,z in dict(finger='digit3_over_digit5',peak='peak_frequency_khz',band='call_bandwidth_khz',dur='call_duration_ms',mass='mass_g',ar='aspect_ratio',wl='wing_loading_N_m2').items(): D[q]=np.log(t[z].where(t[z]>0)).reindex(D.index)
FD=['fruit','nectar','invert','vert']
for q,z in zip(FD,['diet_fruit_pct','diet_nectar_pct','diet_invertebrate_pct','diet_vertebrate_pct']): D[q]=t[z].reindex(D.index)/100
D['family']=fam.reindex(D.index); D['genus']=[k.split('_')[0] for k in D.index]; D['hd']=D.family.isin(HD)|D.index.isin(list(HDS))
# vertical niche: species means after removing the forest, captures; weight from the model's variances
H=S0[(S0.method=='capture')].copy(); fi=pd.factorize(H.landscape_id)[0]; si,sk=pd.factorize(H.key); y=H.y.to_numpy(float); v=H.v.to_numpy(float); q,_=M.fit(y,v,fi,si); V=q[0]*(fi[:,None]==fi)+np.diag(q[2]+v); W=np.linalg.inv(V); Zz=(si[:,None]==np.arange(len(sk))).astype(float); A=Zz.T@W@Zz; one=np.ones(len(sk)); C_=np.linalg.pinv(A); est=C_@(Zz.T@(W@y)); D['height']=pd.Series(est,index=np.array(sk,dtype=object)).reindex(D.index); D['hw']=pd.Series(1/(np.diag(C_)+q[1]),index=np.array(sk,dtype=object)).reindex(D.index); D['forests']=pd.Series(Zz.sum(0),index=np.array(sk,dtype=object)).reindex(D.index)
