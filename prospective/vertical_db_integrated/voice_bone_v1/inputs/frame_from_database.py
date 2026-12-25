import sqlite3,sys,csv,io,base64,pathlib,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from scipy.optimize import minimize
rng=np.random.default_rng(20261225); S27=pathlib.Path('/home/claude/v27/prospective/vertical_db_integrated'); SRC=pathlib.Path('/home/claude/band/src')
db=sqlite3.connect('file:/home/claude/idb/deliver9/batter_vertical_integrated_v9.sqlite?mode=ro',uri=True)
f=np.load(io.BytesIO(base64.decodebytes((SRC/'v43/tree.b64').read_bytes()))); names=pd.Index(f['names']); i,j=np.triu_indices(len(names),1)
A_=np.zeros((20,len(names),len(names))); A_[:,i,j]=A_[:,j,i]=f['v'][f['code']]; K=(1-A_/A_.max((1,2))[:,None,None]).mean(0)
syn={'hsunycteris_thomasi':'lonchophylla_thomasi','gardnerycteris_crenulata':'mimon_crenulatum','lophostoma_silvicola':'lophostoma_silvicolum','dermanura_gnomus':'dermanura_gnoma','cnephaeus_nilssonii':'eptesicus_nilssonii','cnephaeus_serotinus':'eptesicus_serotinus','neoeptesicus_brasiliensis':'eptesicus_brasiliensis','neoeptesicus_furinalis':'eptesicus_furinalis','neoeptesicus_chiriquinus':'eptesicus_chiriquinus','artibeus_anderseni':'dermanura_anderseni','artibeus_cinereus':'dermanura_cinerea','artibeus_glaucus':'dermanura_glauca','artibeus_gnomus':'dermanura_gnoma'}
old=lambda k: syn.get(k,k)
cols=['source_id','landscape_id','panel_id','station','period','method','layer_rank','layer_rel','taxon_original','concept_key','taxon_key','count','effort','tier']
a=pd.read_sql("select "+','.join(cols)+" from int_default_frame_v9 where tier='A' and count is not null and effort>0 and method in('capture','acoustic')",db)
a=a[~((a.landscape_id=='Belarus_E1'))]
b=pd.read_sql("select "+','.join(cols)+" from int_layer_obs where (source_id like 'A+:erasmy_%' or source_id='A2:belarus_matched_nights') and count is not null",db)
b=b[~b.source_id.str.contains('erasmy_E1')]; b['landscape_id']='Belarus'; b['method']='acoustic'; m=b.source_id=='A2:belarus_matched_nights'; b['station']='-'; b['period']='-'; b.loc[m,'effort']=1.0  # one night per row, same seven nights in both layers
def fold(x):
    x=x.copy(); x['pid']=x[['landscape_id','source_id','panel_id','station','period','method']].astype(object).fillna('-').astype(str).agg('|'.join,axis=1); x['k']=x.concept_key.fillna(x.taxon_key); x=x[x.k.notna()]
    lo=x.groupby('pid').layer_rank.transform('min'); hi=x.groupby('pid').layer_rank.transform('max'); x=x[(lo<hi)&((x.layer_rank==lo)|(x.layer_rank==hi))].copy(); x['up']=(x.layer_rank==x.groupby('pid').layer_rank.transform('max')).astype(int)
    # effort summed over nights where the same species-layer cell is repeated (matched nights), else the single value
    g=x.groupby(['pid','landscape_id','method','k','up']).agg(c=('count','sum'),e=('effort','sum'),n=('effort','size')).reset_index(); e=g.groupby(['pid','up']).e.median().unstack(); w=g.pivot_table(index=['pid','landscape_id','method','k'],columns='up',values='c',fill_value=0).reset_index(); w.columns=['panel_id','landscape_id','method','taxon_key','lower','upper']; w['r']=w.panel_id.map(e[1]/e[0]); return w
D=pd.concat([fold(a),fold(b)]); D['n']=D.lower+D.upper; D=D[D.taxon_key.str.match(r'^[a-z]+_[a-z]+$')&D.r.notna()]; ALL=D.copy(); D=D[D.n>=5].copy(); D['u']=D.upper.astype(float); D['q']=D.u/(D.u+D.r*D.lower)
L=pd.read_csv(S27/'v22/limousin.csv'); L=pd.DataFrame(dict(panel_id='Limousin|T7',landscape_id='Limousin',method='acoustic',taxon_key=L.taxon.str.lower().str.replace(' ','_'),lower=L.lower_pct,upper=L.upper_pct,r=1.,n=np.nan,u=np.nan,q=L.upper_pct/(L.upper_pct+L.lower_pct)))
D=pd.concat([D,L],ignore_index=True); D['taxon_key']=D.taxon_key.map(old); D=D.drop_duplicates(['panel_id','taxon_key']); D['tree']=D.taxon_key; D['genus']=D.taxon_key.str.split('_').str[0]
# traits
st=pd.read_csv('/home/claude/band/species_traits.csv',index_col=0); st.index=st.index.map(old); st=st[~st.index.duplicated()]; cov=pd.read_csv(SRC/'v42/coverage.csv',index_col=0)
W=pd.read_sql('select * from int_trait_wide_current',db); W['k']=W.concept_key.map(old); W=W.drop_duplicates('k').set_index('k'); num=lambda c:pd.to_numeric(W[c],errors='coerce')
cas=pd.read_csv(S27/'v15/castillo_table1.csv'); cas['k']=cas.taxon.str.lower().str.replace(' ','_').map(old); cas=(cas.LD3/cas.LD5).groupby(cas.k).mean()
kik=pd.read_csv(S27/'v21/kikwit_digits.csv'); kik=kik[(kik.gate=='eligible')]; kik['k']=kik.taxon.str.lower().str.replace(' ','_'); kik=(kik.reported_d3/kik.reported_d5).groupby(kik.k).mean()
ct=pd.read_csv(S27/'v14/orkney_specimens_v14.csv'); ct=ct[ct.status=='eligible_adult_exact'].groupby(ct.voucher_binomial.str.lower().map(old)).digit3_over_digit5.mean()
R=pd.concat([cov.v42.dropna(),st.ratio.dropna(),cas,kik,ct]); src=np.repeat(['v42','archive','castillo','kikwit','ct'],[cov.v42.notna().sum(),st.ratio.notna().sum(),len(cas),len(kik),len(ct)]); src=pd.Series(src,R.index)[~R.index.duplicated()]; R=R[~R.index.duplicated()]
D['lr']=np.log(D.taxon_key.map(R)); D['rsrc']=D.taxon_key.map(src); D['lb']=-np.log(D.taxon_key.map(st.band).fillna(D.taxon_key.map(num('call_bandwidth_khz')))); D['lp']=np.log(D.taxon_key.map(st.pf).fillna(D.taxon_key.map(num('peak_frequency_khz'))))
gi=num('diet_invertebrate_pct').groupby(num('diet_invertebrate_pct').index.str.split('_').str[0]).agg(['min','max']); D['inv']=D.taxon_key.map(num('diet_invertebrate_pct')); 
fam=st.family.dropna(); gf=fam.groupby(fam.index.str.split('_').str[0]).first(); gf=pd.concat([gf,pd.Series({'mimon':'Phyllostomidae','lonchophylla':'Phyllostomidae','lophostoma':'Phyllostomidae','dermanura':'Phyllostomidae'})]); gf=gf[~gf.index.duplicated()]; D['fam']=D.taxon_key.map(fam).fillna(D.genus.map(gf))
fr={'ametrida','artibeus','dermanura','carollia','mesophylla','platyrrhinus','rhinophylla','sturnira','uroderma','vampyressa','chiroderma','vampyriscus','pygoderma','enchisthenes','sphaeronycteris','centurio'}; ne={'anoura','glossophaga','lonchophylla','choeroniscus','lionycteris','hylonycteris','lichonycteris'}
D['g']=D.genus.map(lambda x:'fruit' if x in fr else 'nectar' if x in ne else 'animal'); hd=['Rhinolophidae','Hipposideridae','Rhinonycteridae']; D['hdc']=D.fam.isin(hd)|(D.genus=='pteronotus')
if __name__=='__main__':
    print(D.groupby(['method','landscape_id']).agg(p=('panel_id','nunique'),s=('taxon_key','nunique'),n=('n','sum'),band=('lb',lambda s:s.notna().sum()),dig=('lr',lambda s:s.notna().sum())).to_string()); print('species',D.groupby('method').taxon_key.nunique().to_dict()); print('digit source in use',D.drop_duplicates('taxon_key').rsrc.value_counts().to_dict())
    x=D[(D.method=='acoustic')]; print('acoustic without diet',sorted(x[x.inv.isna()].taxon_key.unique())); print('no band',sorted(x[x.lb.isna()&~x.hdc].taxon_key.unique())); print('not in tree',sorted(set(D.tree)-set(names))); print('no family',sorted(D[D.fam.isna()].taxon_key.unique()))
    c=D[D.method=='capture']; print('phyll without digit',sorted(c[(c.fam=='Phyllostomidae')&c.lr.isna()].taxon_key.unique())); print(D[D.landscape_id=='Limousin'][['taxon_key','q','lb','inv']].round(2).to_string())
