"""python3 run_more.py <v9 sqlite>. Rules in PLAN.md. Uses effect(), repeat() from ../run.py."""
import sys,sqlite3
src=open('../run.py').read().replace("H=pathlib.Path(__file__).resolve().parent","H=pathlib.Path('..').resolve()"); exec(src.split("R=[]; add=")[0]); exec("def repeat"+src.split("def repeat")[1].split("R.append(repeat")[0])
db=sqlite3.connect(f'file:{sys.argv[1]}?mode=ro',uri=True); W=pd.read_csv('../../../legacy/bandwidth_v1/inputs/species_traits.csv').set_index('current_key')
lr=np.log(W.ratio); lb=-np.log(W.band); chk=pd.concat([SP.lr,lr],axis=1,keys=['a','b']).dropna(); print('trait table against frame: species',len(chk),'max diff',(chk.a-chk.b).abs().max())
o=pd.read_sql("select landscape_id,panel_id,layer_native,concept_key k,sum(count) n,avg(proportion) p from int_layer_obs where concept_key is not null and source_id in('B:bonaccorso_bci','B:iwokrama','B:pakitza','B:san_rafael_4','A:Garcia_Herrera_Tolima','B:yurubi','B:andreozzi') group by 1,2,3,4",db)
iw=pd.read_sql('select sp k,total79,lower_pct46 lo,upper_pct46 up from exp_iwokrama',db); iw=iw.apply(lambda c:pd.to_numeric(c,errors='coerce') if c.name!='k' else c)
low={'BCI':['ground'],'Pakitza':['h0_5'],'San_Rafael':['A'],'Tolima':['lower'],'Yurubi':['lower'],'Redwood_CA':['ground']}; up={'BCI':['subcanopy'],'Pakitza':['h6_10','h11_15','h16_20','h_gt20'],'San_Rafael':['D'],'Tolima':['upper'],'Yurubi':['upper'],'Redwood_CA':['treetop']}
F=[]
for l in low:
    g=o[o.landscape_id==l]; a=g[g.layer_native.isin(low[l])].groupby(['panel_id','k']).n.sum(); b=g[g.layer_native.isin(up[l])].groupby(['panel_id','k']).n.sum(); d=pd.concat([a,b],axis=1,keys=['lower','upper']).fillna(0).reset_index(); d['landscape_id']=l; F.append(d)
i=iw.dropna(); i=i[i.k.notna()&(i.lo+i.up>0)]; F.append(pd.DataFrame(dict(panel_id='pooled',k=i.k,lower=i.total79*i.lo/(i.lo+i.up),upper=i.total79*i.up/(i.lo+i.up),landscape_id='Iwokrama')))
bl=pd.read_csv('belem.csv'); bl['k']=bl.taxon.str.lower().str.strip().str.replace(' ','_'); F.append(pd.DataFrame(dict(panel_id='pooled',k=bl.k,lower=bl.n_total*(100-bl.canopy_pct)/100,upper=bl.n_total*bl.canopy_pct/100,landscape_id='Belem')))
F=pd.concat(F); syn={'cnephaeus_nilssonii':'eptesicus_nilssonii'}; cur=pd.read_sql('select concept_key,current_key from int_species_current',db).set_index('concept_key').current_key
F['taxon_key']=[k if (k in W.index or k in SP.index) else cur.get(k,k) for k in F.k]; F=F.groupby(['landscape_id','panel_id','taxon_key'],as_index=False)[['lower','upper']].sum(); F['n']=F.lower+F.upper; F=F[F.n>=5].copy(); F['q']=F.upper/F.n; F['panel_id']=F.landscape_id+'|'+F.panel_id
new=[k for k in F.taxon_key.unique() if k not in SP.index]; add=pd.DataFrame(index=new); add['lr']=lr.reindex(new); add['lb']=lb.reindex(new); add['fam']=W.family.reindex(new); SP=pd.concat([SP,add]); 
for c,v in(('lr',lr),('lb',lb)): SP[c]=SP[c].fillna(v.reindex(SP.index))
for k in new:
    if k not in cm.fams.index and isinstance(add.fam[k],str): cm.fams[k]=add.fam[k]
F['fam']=F.taxon_key.map(SP.fam); F.to_csv('added_surveys.csv',index=False)
print(F.assign(r=F.taxon_key.map(SP.lr).notna(),b=F.taxon_key.map(SP.lb).notna()).groupby('landscape_id').agg(species=('taxon_key','nunique'),records=('n','sum'),with_ratio=('r','sum'),with_band=('b','sum')).round(0).to_string())
base=cm.ca[~cm.ca.landscape_id.isin(['Tolima'])][['landscape_id','panel_id','taxon_key','q','n','fam']]; bone=F[~F.landscape_id.isin(['Redwood_CA'])]; six=bone[bone.landscape_id!='Belem']
O=[]
def go(n,d,x): 
    r=effect(d,x,n,''); O.append(r); print(f"{n}: rho {r['rho']:.2f} [{r['lo']:.2f},{r['hi']:.2f}] forests {r['forests']} positive {r['positive']} species {r['species']} P {r['p_shuffle']:.4f}/{r['p_tree']:.4f} I2 {r['I2']:.0f}  {r['forest_rho'] if len(r['forest_rho'])<10 else ''}")
go('bone, old 16',base,'lr'); go('bone, six new forests',six,'lr'); go('bone, six new + Belem',bone,'lr'); go('bone, all in database (22)',pd.concat([base,six]),'lr'); go('bone, all + Belem (23)',pd.concat([base,bone]),'lr')
P=lambda d:d[d.fam=='Phyllostomidae']; go('bone, phyllostomids, six new',P(six),'lr'); go('bone, phyllostomids, all + Belem',P(pd.concat([base,bone])),'lr'); go('bone, other families, all + Belem',pd.concat([base,bone]).query("fam!='Phyllostomidae'"),'lr')
ie=cm.ie[['landscape_id','panel_id','taxon_key','q','n','fam']]; rw=F[F.landscape_id=='Redwood_CA']; go('voice, old 9',ie,'lb'); go('voice, Redwood',rw,'lb') if rw.taxon_key.map(SP.lb).notna().sum()>=4 else None; go('voice, 10',pd.concat([ie,rw]),'lb')
for n,d in(('order, captures, old',base),('order, captures, all + Belem',pd.concat([base,bone])),('order, new against old only',None)):
    if d is not None: r=repeat(d,n); O.append(r); print(n,'rho %.2f [%.2f,%.2f] forests %d pairs %d positive %d%% P %.4f'%(r['rho'],r['lo'],r['hi'],r['forests'],r['pairs'],r['positive'],r['p']))
u=pd.concat([base,bone]); g=u.groupby(['taxon_key']); print('total captures',int(u.n.sum()),'species',u.taxon_key.nunique(),'forests',u.landscape_id.nunique(),'with ratio species',u[u.taxon_key.map(SP.lr).notna()].taxon_key.nunique(),'their captures',int(u[u.taxon_key.map(SP.lr).notna()].n.sum()))
pd.DataFrame(O).drop(columns='forest_rho').to_csv('results.csv',index=False)
