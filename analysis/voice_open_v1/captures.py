"""python3 captures.py : insect-eaters caught in nets at two heights - no recorder involved (exploratory)"""
from lib import *
S=pd.read_csv('../complete_v1/inputs/surveys.csv'); kk=K_.drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S['key']=S.taxon_key.map(kk).fillna(S.taxon_key); S=S[(S.method=='capture')&(S.landscape_id!='Greensboro')]; S['region']=S.landscape_id; S['y']=S.q
def run(nm,d,x='V',minn=4,**k):
    d=d.groupby(['region','key']).agg(y=('y','mean'),n=('n','sum')).reset_index(); d=add_traits(d)
    try: r=pool(d,x,n=9999,minn=minn,**k); print(f"{nm:52s} {x:6s} k{r['k']:2d} sp{r['species']:3d} +{r['positive']:2d} rho {r['rho']:+.2f} P {r['p_shuffle']:.4f}/{r['p_tree']:.4f}",r['regions'] if r['k']<12 else ''); return r
    except (ValueError,ZeroDivisionError,IndexError) as e: print(nm,'not enough',str(e)[:60])
I=S[(S.invertebrate_diet.fillna(100)>=90)&(S.family!='Phyllostomidae')]
for x in('V','peak','band','dur','finger','mass'): run('caught insect-eaters, not Phyllostomidae',I,x)
run('same, at least 3 species',I,minn=3); run('same, 3 or more animals per species',I[I.n>=3],minn=3); P=S[S.family=='Phyllostomidae']; run('Phyllostomidae',P); run('Phyllostomidae',P,'finger')
print('---'); run('caught, at least 3 species',I,'peak',minn=3); run('caught, at least 3 species | mass',I,'V',minn=3,ctrl=['mass']); 
W=I.groupby(['region','key']).agg(y=('y','mean'),n=('n','sum')).reset_index(); W=add_traits(W); print(W[W.region.isin(['Paracou','Iwokrama','Guaribas_SEMA3'])][['region','key','n','y','V','peak','finger','family']].sort_values(['region','y']).round(2).to_string())
print('--- recordings inside the forest, ten forests of the synthesis, with the combined voice axis'); A=pd.read_csv('../complete_v1/inputs/surveys.csv'); A['key']=A.taxon_key.map(kk).fillna(A.taxon_key); A=A[(A.method=='acoustic')&(A.invertebrate_diet.fillna(100)>=90)&~A.high_duty&(A.landscape_id!='Greensboro')]; A['region']=A.landscape_id; A['y']=A.q
for x in('V','peak','band','dur','finger'): run('recorded inside forest',A,x)
R=[]
for nm,d,x,k in(('caught insect-eaters',I,'V',{}),('caught insect-eaters',I,'peak',{}),('caught insect-eaters',I,'finger',{}),('caught insect-eaters, voice | mass',I,'V',dict(ctrl=['mass'])),('caught insect-eaters, at least 3 species',I,'V',dict(minn=3)),('recorded inside forest',A,'V',{}),('Phyllostomidae caught',P,'V',{}),('Phyllostomidae caught',P,'finger',{})):
    r=run(nm,d,x,**k); 
    if r: R.append(dict(test=nm,trait=x,**r))
pd.DataFrame(R).to_csv('results/captures.csv',index=False)
