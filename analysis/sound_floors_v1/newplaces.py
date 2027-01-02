"""python3 newplaces.py > results/newplaces.txt : see PLAN3.md"""
import os,io,contextlib; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); src=open('measured.py').read(); g=dict(__file__=os.path.join(HERE,'measured.py'))
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index("print('## MAIN")],g)
pool,prep,t,np,pd,FAM,cm,back=[g[k] for k in('pool','prep','t','np','pd','FAM','cm','back')]; T='../../database/tables/'; L=pd.read_csv(T+'layer_records.csv.gz',low_memory=False); L=L[L.accepted_key.notna()]; h=pd.read_csv(T+'heights.csv.gz',low_memory=False); R=[]
def add(place,s,new,kind): R.extend(dict(region=place,key=k,y=float(v),new=new,kind=kind) for k,v in s.items() if np.isfinite(v))
q=L[(L.source_id=='C:kenya_meru')&(L.presence>0)]; add('Meru',q.groupby('accepted_key').height_hi_m.max(),1,'microphones 0, 20, 35 m')
q=L[L.source_id=='N:Guadeloupe'].groupby(['accepted_key','layer']).presence.sum().unstack(fill_value=0); q=q[q.sum(axis=1)>0]; add('Guadeloupe',q.upper/(q.upper+q.lower),1,'microphones, two levels')
i=pd.read_csv('../complete_v1/inputs/isotope_heights.csv'); nm=pd.read_csv(T+'species_names.csv.gz').drop_duplicates('name_in_source').set_index('name_in_source').accepted_key; i['k']=i.species.map(lambda x:x if x in FAM.index else nm.get(x,x))
for p in('La_Selva','Tiputini'): add(p,i[i.forest==p].groupby('k').food_m.mean(),1,'food height from carbon isotopes')
q=L[(L.source_id=='A2:polillo_panels_effort')&L.layer.isin(['ground','subcanopy'])].groupby(['accepted_key','layer']).agg(c=('count','sum'),e=('effort','sum')); q=(q.c/q.e).unstack(); q=q[(q.sum(axis=1)>0)]; add('Polillo',q.subcanopy/(q.subcanopy+q.ground),1,'nets, effort known')
q=h[h.landscape_id=='Khammouan_Limestone'].dropna(subset=['accepted_key']).copy(); q['m']=(q.height_lo_m+q.height_hi_m)/2; q['w']=q.n.fillna(1); add('Khammouan',q.groupby('accepted_key').apply(lambda x:np.average(x.m,weights=x.w),include_groups=False),1,'height of capture')
m=pd.read_csv('../new_sources_v1/inputs/masts.csv').set_index('accepted_key').share_high; add('Masts, Europe',m,0,'48 masts')
q=L[L.source_id.str.startswith('K:drone')]; q=q.assign(u=q.layer.ne('ground')).groupby(['accepted_key','u']).agg(c=('count','sum'),e=('effort','sum')); q=(q.c/q.e).unstack(); q=q[q.sum(axis=1)>0]; add('Germany, 104 m',q[True]/(q[True]+q[False]),0,'drone')
q=L[L.source_id=='B:menzel'].groupby(['accepted_key','layer']).rate.sum().unstack(); add('South Carolina',q.above/(q.above+q.below),0,'microphones')
f=h[(h.source=='int_flight_positions')&h.accepted_key.notna()]; tr=f.groupby(['site','accepted_key','track']).height_m.mean().groupby(['site','accepted_key']).mean().reset_index(); tr['r']=tr.groupby('site').height_m.rank(pct=True); z=tr.groupby('site').accepted_key.transform('nunique'); add('France, 3-D array',tr[z>=4].groupby('accepted_key').r.mean(),0,'3-D positions')
v_=t[['diet_fruit_pct','diet_nectar_pct']].sum(axis=1,min_count=1).fillna(t.diet_plant_pct); veg=lambda k:bool(t.foraging_group.get(k) in('fruit','nectar') or (not isinstance(t.foraging_group.get(k),str) and v_.get(k,0)>=50)); D=prep(pd.DataFrame(R)); D=D[(D.fam!='Pteropodidae')&~D.hd&~D.key.map(veg)&~(D.dur<np.log(.5))]; D.to_csv('results/newplaces.csv',index=False); E=D[D.dur.notna()]
print(E.groupby(['new','region','kind']).agg(species=('key','nunique'),levels=('y','nunique'),shortest=('dur',lambda x:round(float(np.exp(x.min())),1)),longest=('dur',lambda x:round(float(np.exp(x.max())),1))).to_string())
seen=set(pd.read_csv('results/nets.csv').key)|set(pd.read_csv('results/recordings.csv').key); print('species in the new places %d, of which not in the 22 surveys %d'%(E[E.new==1].key.nunique(),len(set(E[E.new==1].key)-seen)))
def line(l,d,**k):
    r=pool(d,'dur',minn=4,**k); p=max(r['p_shuffle'],r['p_tree']); print('%-40s places %2d species %3d rho %+.2f positive %d/%d P shuffle %.4f tree %.4f'%(l,r['k'],r['species'],r['rho'],r['positive'],r['k'],r['p_shuffle'],r['p_tree'])); print('   ',r['regions']); return r
print('\n## MAIN places never compared with calls'); M=line('new places',E[E.new==1]); print('\n## shown beside it'); line('places compared with calls before',E[E.new==0]); line('all of them',E)
for p in E[E.new==1].region.unique(): 
    try: line('new, without '+p,E[(E.new==1)&(E.region!=p)])
    except Exception: pass
# chance to find rho .43 in places this small
rng=np.random.default_rng(1); P=[x for _,x in E[E.new==1].groupby('region') if len(x)>=4 and x.y.nunique()>1]; hit=[]
for _ in range(300):
    d=pd.concat([x.assign(y=(lambda a:.45*(a-a.mean())/a.std()+np.sqrt(1-.45**2)*rng.standard_normal(len(a)))(x.dur)) for x in P]); r=pool(d,'dur',n=399,seed=int(rng.integers(1e6)),minn=4); hit.append(max(r['p_shuffle'],r['p_tree'])<.05)
print('\nchance of P<.05 if the relation is as strong as before (.43): %.0f%%'%(100*np.mean(hit)))
print('\n'+E[E.new==1].assign(ms=np.exp(E.dur)).sort_values(['region','ms'])[['region','key','ms','y']].round(2).to_string(index=False))
