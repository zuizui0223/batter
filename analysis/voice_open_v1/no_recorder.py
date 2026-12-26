"""python3 no_recorder.py : nets (upper against lower net, insect-eaters) and direct sight only. Added after hearing.py showed that recordings above the canopy cannot settle the question."""
from lib import *
S=pd.read_csv('../complete_v1/inputs/surveys.csv'); kk=K_.drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S['key']=S.taxon_key.map(kk).fillna(S.taxon_key); I=S[(S.method=='capture')&(S.landscape_id!='Greensboro')&(S.invertebrate_diet.fillna(100)>=90)&(S.family!='Phyllostomidae')]
W=I.groupby(['landscape_id','key']).agg(y=('q','mean'),n=('n','sum')).reset_index().rename(columns={'landscape_id':'region'}); W['how']='net'; E=pd.read_csv('inputs/openness_known.csv'); E=E[E.how=='eye'][['region','key','y','n','how']]; X=add_traits(pd.concat([W,E],ignore_index=True)); X.to_csv('results/no_recorder_rows.csv',index=False); R=[]
def go(nm,d,x='V',**k):
    try: r=pool(d,x,**{'n':19999,**k})
    except (ValueError,ZeroDivisionError,IndexError): print('not enough',nm); return
    R.append(dict(test=nm,trait=x,**r)); print(f"{nm[:56]:56s} {x:6s} k{r['k']:2d} sp{r['species']:3d} +{r['positive']:2d} rho {r['rho']:+.2f} P {r['p_shuffle']:.4f}/{r['p_tree']:.4f}",r['regions'] if len(R)<3 else '')
rez=lambda d:add_traits(d[['region','key','y','n','how']])
go('nets and sight, 4 or more species',X); go('nets and sight, 3 or more species',X,minn=3)
for x in('peak','band','dur','mass','finger','wl','ar'): go('nets and sight',X,x)
for c in('mass','finger','wl','ar'): go('voice with '+c+' held',X,ctrl=[c]); go(c+' with voice held',X,c,ctrl=['V'])
for r in('Paracou','Iwokrama','Guaribas_SEMA3','Kimberley','Pafuri'): go('without '+r,rez(X[X.region!=r]),n=4999)
for f in('Molossidae','Emballonuridae','Vespertilionidae'): go('without '+f,rez(X[X.family!=f]),n=4999)
go('5 or more animals or sightings',rez(X[X.n>=5]),n=4999); go('10 or more',rez(X[X.n>=10]),n=4999)
gl=X.key.str.startswith(('nyctophilus','myotis')); go('aerial hunters only (no Myotis, Nyctophilus)',rez(X[~gl]),n=4999)
pd.DataFrame(R).to_csv('results/no_recorder.csv',index=False)
