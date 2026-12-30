import numpy as np,pandas as pd
from scipy.stats import rankdata,spearmanr,false_discovery_control
DB='inputs/'; t=pd.read_csv(DB+'traits.csv.gz').set_index('accepted_key'); fam=pd.read_csv(DB+'species.csv.gz').set_index('accepted_key').family; nm=pd.read_csv(DB+'species_names.csv.gz').drop_duplicates('name_in_source').set_index('name_in_source').accepted_key
c=pd.read_csv('inputs/geocells3d.csv.gz').set_index('id'); L=pd.read_csv('inputs/geolists.csv.gz').set_index('id').taxa; s=pd.read_csv('inputs/geospecies.csv.gz').set_index('taxon_id').species.str.lower().str.replace(' ','_').map(lambda k:nm.get(k,k))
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
R={k:[i for i in v if i in c.index] for k,v in R.items() if isinstance(k,str)}
HDS={'pteronotus_parnellii','pteronotus_alitonus','pteronotus_rubiginosus','pteronotus_mesoamericanus','pteronotus_portoricensis'}
HD={'Rhinolophidae','Hipposideridae','Rhinonycteridae'}

U=pd.DataFrame(index=t.index); U['family']=fam.reindex(U.index); cf=U.family.isin(HD)|U.index.isin(HDS); lg=lambda c_:np.log(t[c_].where(t[c_]>0))
U['voice_low']=-lg('peak_frequency_khz').where(~cf); U['voice_long']=lg('call_duration_ms').where(~cf); U['finger']=lg('digit3_over_digit5'); U['aspect']=lg('aspect_ratio'); U['loading']=lg('wing_loading_N_m2'); U['mass']=lg('mass_g'); TRN=['voice_low','voice_long','finger','aspect','loading','mass']
br_=lambda f:pd.Series({k:f(c.loc[v]) for k,v in R.items() if len(v)>=5}); cells=br_(len)
N_=pd.DataFrame(index=U.index); N_['cold_winter']=-br_(lambda q:q.cold.mean()); N_['rain']=br_(lambda q:q.rain.mean()); N_['season']=br_(lambda q:q.season.mean()); sdT,sdR=br_(lambda q:q.cold.std()),br_(lambda q:q.rain.std()); b_=pd.concat([sdT,sdR,np.log(cells)],axis=1).dropna(); rr=b_.rank(); z_=lambda x:(x-x.mean())/x.std(); w_=(z_(rr[0])+z_(rr[1])).values; X_=np.c_[np.ones(len(rr)),rr[2]]; N_['climate_breadth']=pd.Series(w_-X_@np.linalg.lstsq(X_,w_,rcond=None)[0],index=b_.index)
N_['plant_share']=t.diet_plant_pct if 'diet_plant_pct' in t else np.nan; pr=pd.read_csv('inputs/tools.csv').rename(columns={'Unnamed: 0':'k'}); pr=pr.set_index(pr.columns[0]); N_['beetles']=pr.beetle; N_['flies']=pr.fly; N_['moths']=pr.moth
fh=pd.read_csv('inputs/food.csv',index_col=0); N_['food_height']=fh.value; U['finger']=U.finger.where(~U.index.isin(fh.index),fh.finger.reindex(U.index)).fillna(U.finger)
U.loc['lampronycteris_brachyotis','voice_long']=np.nan
D=U.join(N_).join(pd.read_csv('inputs/vegetation.csv',index_col=0)[['trees','height','lai','coverage','overlap']]).join(pd.read_csv('inputs/atlas.csv.gz',index_col=0)[['realm','diet_primary']])
D.loc[~((D.coverage>=.5)&(D.overlap>=10)),['trees','height','lai']]=np.nan
D.loc[~D.diet_primary.eq(True),'plant_share']=np.nan
for tag in ['capture','acoustic']:
 r=pd.read_csv('inputs/'+tag+'_records.csv')
 if tag=='acoustic':r=r[~r.forest.isin(['Nouragues','Bavarian','Greensboro'])]
 D[tag]=r.groupby('bat').upper.mean()
D=D.reindex(pd.read_csv('names.csv').accepted_key)
D.to_csv('panel.csv')
import runpy
runpy.run_path('rank.py')
