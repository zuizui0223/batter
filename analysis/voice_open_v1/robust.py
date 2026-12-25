"""python3 robust.py : attempts to break the result (exploratory)"""
from lib import *
D=pd.read_csv('results/all_rows.csv'); g=pd.read_csv('inputs/foraging_group.csv').set_index('accepted_key').foraging_group.to_dict()
AER={'miniopterus','taphozous','saccolaimus','mops','otomops','tadarida','chalinolobus','scotorepens','scotophilus','scotoecus','coleura','laephotis','pipistrellus','nyctalus','ozimops'}; GL={'nyctophilus','plecotus','nycteris'}
def grp(k):
    k=k.split('+')[0]; x=g.get(k); e=k.split('_')[0]
    return x if isinstance(x,str) else 'aerial' if e in AER else 'animal_glean' if e in GL or k=='myotis_blythii' else 'trawl' if k in('myotis_capaccinii','myotis_macropus') else None
D['g']=[grp(k) for k in D.key]; print('no group',D[D.g.isna()].key.unique()); F=D[D.kind!='open land']; R=[]
def go(nm,d,x='V',**k):
    try: r=pool(d,x,n=4999,**k)
    except (ValueError,ZeroDivisionError,IndexError): print('  not enough',nm); return
    R.append(dict(test=nm,trait=x,**r)); print(f"{nm[:66]:66s} {x:6s} k{r['k']:2d} sp{r['species']:3d} +{r['positive']:2d} rho {r['rho']:+.2f} P {r['p_shuffle']:.4f}/{r['p_tree']:.4f}")
def rez(d): return add_traits(d.drop(columns=['V','family','peak','band','dur','mass','finger','wl','ar']))
print('--- groups'); go('open air, aerial hunters only',rez(F[F.g=='aerial'])); go('gaps, aerial hunters only',rez(F[(F.g=='aerial')&(F.kind=='gap')])); go('above canopy, aerial hunters only',rez(F[(F.g=='aerial')&(F.kind=='above canopy')])); go('everything, aerial hunters only',rez(D[D.g=='aerial']))
H=F.copy(); H['glean']=(H.g!='aerial').astype(float); go('open air, gleaners and trawlers held constant',H,ctrl=['glean']); go('open land, without ground and leaf gleaners',rez(D[(D.kind=='open land')&(D.g!='animal_glean')])); go('new regions, without gleaners',rez(D[(D.new==1)&(D.g!='animal_glean')]))
print('--- leave one region out'); 
lo=[pool(F[F.region!=r],'V',n=1999) for r in F.region.unique()]; print('open air:',[(r,round(float(x['rho']),2),round(x['p_shuffle'],4),round(x['p_tree'],4)) for r,x in zip(F.region.unique(),lo)])
gp=F[F.kind=='gap']; lo=[pool(gp[gp.region!=r],'V',n=1999) for r in gp.region.unique()]; print('gaps:',[(r,round(float(x['rho']),2),round(x['p_shuffle'],4),round(x['p_tree'],4)) for r,x in zip(gp.region.unique(),lo)])
print('--- leave out groups'); F['genus']=F.key.str.split('_').str[0]
for nm,m in(('Molossidae',F.family=='Molossidae'),('Emballonuridae',F.family=='Emballonuridae'),('Nyctalus',F.genus=='nyctalus'),('Vespertilio',F.genus=='vespertilio'),('Myotis',F.genus=='myotis'),('Pipistrellus',F.genus=='pipistrellus'),('Nyctalus, Vespertilio, Molossidae',F.genus.isin(['nyctalus','vespertilio'])|(F.family=='Molossidae'))): go('open air without '+nm,rez(F[~m]))
go('open air, Vespertilionidae only',rez(F[F.family=='Vespertilionidae'])); go('gaps without Nyctalus, Vespertilio, Molossidae',rez(F[(F.kind=='gap')&~(F.genus.isin(['nyctalus','vespertilio'])|(F.family=='Molossidae'))]))
print('--- other voice values'); eb=pd.read_csv('inputs/traits_eurobatrait.csv').set_index('accepted_key'); L2=L.copy()
for a,b,s in(('peak','peak_frequency_khz',-1),('band','call_bandwidth_khz',-1),('dur','call_duration_ms',1)): v=s*np.log(eb[b]); L2.loc[v.index.intersection(L2.index),a]=v[v.index.intersection(L2.index)].combine_first(L2.loc[v.index.intersection(L2.index),a])
base=F.drop(columns=['V','family','peak','band','dur','mass','finger','wl','ar']); go('open air, EuroBaTrait voice values first',add_traits(base,L2)); go('gaps, EuroBaTrait voice values first',add_traits(base[base.kind=='gap'],L2)); m3=F[['peak','band','dur']].notna().all(axis=1); go('open air, species with all three values',rez(F[m3]))
print('--- one place counted once'); one=D[~D.region.isin(['Kilimanjaro, forest plots','Germany, 104 m'])]; go('everything, one comparison per place',rez(one))
print('--- Borneo added at its published value (-.56, 7 groups)'); 
for nm,d in(('gaps',gp),('open air',F),('everything',D)):
    r=pool(d,'V',n=199); z=np.arctanh([x[0] for x in r['regions'].values()]); w=np.array([max(x[1]-3,1) for x in r['regions'].values()],float); print('  ',nm,round(float(r['rho']),2),'->',round(float(np.tanh(((z*w).sum()+np.arctanh(-.56)*4)/(w.sum()+4))),2))
pd.DataFrame(R).to_csv('results/robust.csv',index=False)
