"""python3 pteropodidae_measured.py : how good are single-specimen CT finger ratios, and does the Old World fruit bat result survive that error? Also the main bone results on measured digits only."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE)
tv=pd.read_csv('../../database/tables/trait_values.csv.gz',low_memory=False); a,b=[tv[(tv.trait==t)&~tv.source.str.contains('Orkney')].groupby(['accepted_key','source']).value.mean() for t in('digit3_mm','digit5_mm')]; m=np.log(a/b).dropna().groupby('accepted_key').mean()
o=tv[(tv.trait=='digit3_over_digit5')&tv.source.str.contains('Orkney')].groupby('accepted_key').value.first(); e=(np.log(o)-m).dropna(); sd=e.std(); print(f'CT against measured digits: {len(e)} species, mean difference {e.mean():.3f}, sd {sd:.3f}, median absolute {e.abs().median():.3f}')
S=pd.read_csv('../complete_v1/inputs/surveys.csv'); kk=K_.drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S['key']=S.taxon_key.map(kk).fillna(S.taxon_key); S['region']=S.landscape_id; S=S[S.landscape_id!='Greensboro']
P=S[(S.family=='Pteropodidae')&(S.method=='capture')].copy(); j=P.key=='ptenochirus_jagorii'; P.loc[j,'bone']=m['ptenochirus_jagorii']; P.loc[j,'bone_level']=1
def tab(s): return s.groupby(['region','key']).agg(y=('q','mean'),finger=('bone','first'),lev=('bone_level','first'),mass=('mass','first')).reset_index()
d=tab(P); v=d.dropna(subset=['finger']).drop_duplicates('key').set_index('key'); print('fruit bat species in forests with a ratio',len(v),'measured digits (level 1-2)',int((v.lev<=2).sum()),'spread sd',round(v.finger.std(),3))
for nm,q,mm in(('all levels, Ptenochirus jagorii measured',d,3),('same, 4 or more species',d,4),('measured digits only',d[d.lev<=2],3)):
    try: r=pool(d if q is d else q,'finger',minn=mm); print(nm,{k:(round(float(x),3) if not isinstance(x,(dict,int)) else x) for k,x in r.items()})
    except Exception as ex: print(nm,'not enough species')
rng=np.random.default_rng(5); z=[]
for _ in range(1000):
    f=v.finger+np.where(v.lev<=2,0,rng.normal(0,sd,len(v))); q=d.copy(); q['finger']=q.key.map(f); w=[(np.arctanh(np.clip(pd.Series(h.finger.rank()).corr(h.y.rank()),-.97,.97)),max(len(h)-3,1)) for _,h in q.dropna(subset=['finger']).groupby('region') if len(h)>=3 and h.y.nunique()>1]; z.append(np.tanh(sum(a*b for a,b in w)/sum(b for _,b in w)))
print('rho after adding CT-size error to the unmeasured values: median',round(np.median(z),2),'5-95%',np.quantile(z,[.05,.95]).round(2),'share positive',round(np.mean(np.array(z)>0),2))
A=S.copy(); A['region']=A.landscape_id+' '+A.method
for nm,s in(('Phyllostomidae',S[(S.family=='Phyllostomidae')&(S.method=='capture')]),('fruit-eating Phyllostomidae',S[(S.family=='Phyllostomidae')&(S.method=='capture')&(S.guild=='fruit')]),('all families',A),('without Phyllostomidae',A[A.family!='Phyllostomidae'])):
    for L_ in(3,2,1): q=s[s.bone_level<=L_]; r=pool(tab(q),'finger'); print(f"{nm:30s} levels 1-{L_} forests {r['k']} species {r['species']} rho {r['rho']:.2f} P {r['p_shuffle']:.4f}/{r['p_tree']:.4f}")
print('--- species whose value is exactly the single CT specimen, whatever its level says'); raw=tv[(tv.trait=='digit3_over_digit5')&tv.source.str.contains('Orkney')].copy(); raw['l']=np.log(raw.value); ct=raw.groupby('accepted_key').l.agg(list); A['ct']=[k in ct.index and np.isfinite(b) and min(abs(b-x) for x in ct[k])<2e-4 for k,b in zip(A.key,A.bone)]; S['ct']=A.ct.values
u=A.dropna(subset=['bone']).drop_duplicates('key'); u=u[u.bone_level<=3]; print('species at levels 1-3',len(u),'CT only',int(u.ct.sum()),'by family',u[u.ct].family.value_counts().to_dict()); print('fruit bats not CT, levels 1-3',sorted(u[(u.family=='Pteropodidae')&~u.ct].key))
for nm,s in(('Phyllostomidae',S[(S.family=='Phyllostomidae')&(S.method=='capture')]),('fruit-eating Phyllostomidae',S[(S.family=='Phyllostomidae')&(S.method=='capture')&(S.guild=='fruit')]),('all families',A),('without Phyllostomidae',A[A.family!='Phyllostomidae'])):
    q=s[(s.bone_level<=3)&~s.ct]; r=pool(tab(q),'finger'); print(f"{nm:30s} without CT-only species: forests {r['k']} positive {r['positive']} species {r['species']} rho {r['rho']:.2f} P {r['p_shuffle']:.4f}/{r['p_tree']:.4f}")
