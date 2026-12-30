"""python3 added.py : three more fruit bats of the Old World, and two disputed values"""
import io,contextlib; src=open('bats_only.py').read()
with contextlib.redirect_stdout(io.StringIO()): exec(src.split("for nm,D in(('all',s)")[0])
A=pd.read_csv('inputs/pteropodid_digits_added.csv'); A['lr']=np.log(A.digit3_mm/A.digit5_mm); r=A.groupby(['use','species']).lr.mean(); print(np.exp(r).round(3).to_string()); print('in the database:',{k:round(float(np.exp(s.finger.get(k,np.nan))),3) for k in A.species.unique()})
v=pd.read_csv(DB+'trait_values.csv.gz',low_memory=False); e=v[v.accepted_key.astype(str).str.startswith('eonycteris')&v.trait.str.contains('digit')]; print(e[['accepted_key','trait','value','source','life_stage']].to_string())
p0=s[(s.family=='Pteropodidae')&s.finger.notna()]; b=np.polyfit(p0.finger,p0.value,1); print('\nprediction from the 18 species, metres'); 
for k,x in r['new'].items(): print('  ',k,'ratio %.3f predicted %.1f seen %.1f (family mean %.1f), plants %d'%(np.exp(x),np.exp(np.polyval(b,x)),np.exp(s.value[k]),np.exp(p0.value.mean()),s.plants[k]))
def go(nm,q):
    z=[rho(q[q.family=='Pteropodidae'],'finger'),rho(q,'finger')]; print(nm,'| Pteropodidae %.2f (n %d) P shuffle %.4f tree %.4f | both families %.2f P %.4f'%(z[0]['rho'],list(z[0]['by_family'].values())[0][1],z[0]['P_shuffle'],z[0]['P_tree'],z[1]['rho'],z[1]['P'])); return q
print(); go('18 species as before',s); q=s.copy(); [q.__setitem__('finger',q.finger.where(q.index!=k,x)) for k,x in r['new'].items()]; go('+ 3 new',q)
w=q.copy(); w.loc['eonycteris_spelaea','finger']=r['alternative','eonycteris_spelaea']; go('+ 3 new, Eonycteris replaced',w); m=w.copy(); m.loc['cynopterus_brachyotis','finger']=(m.finger['cynopterus_brachyotis']+r['alternative','cynopterus_brachyotis'])/2; go('  and C. brachyotis averaged',m)
go('+ 3 new, without Eonycteris',q.drop('eonycteris_spelaea')); go('worst case, species with 2+ plants',m[(m.plants>=2)]); lev={'eonycteris_spelaea','macroglossus_minimus','rousettus_amplexicaudatus','myonycteris_torquata','nyctimene_robinsoni'}; go('without values from range midpoints or relatives',m.drop([k for k in lev if k in m.index])); 
v2=v[(v.trait=='digit3_over_digit5')&(v.life_stage=='subadult')].accepted_key.unique(); print('subadult CT:',[k for k in v2 if k in p0.index]); go('without subadult CT',m.drop([k for k in v2 if k in m.index and m.family[k]=='Pteropodidae']))
m.to_csv('results/bats_only_species_added.csv')
