"""python3 same_diet_checks.py : finger ratio among fruit-eating Phyllostomidae, all value levels"""
import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'../voice_open_v1'))
from lib import *
S=pd.read_csv('../complete_v1/inputs/surveys.csv'); print(list(S.columns))
kk=K_.drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S['key']=S.taxon_key.map(kk).fillna(S.taxon_key); S=S[(S.method=='capture')&(S.landscape_id!='Greensboro')]
dc=[c for c in S.columns if 'diet' in c or 'guild' in c or 'fruit' in c or 'forag' in c]; print(S.drop_duplicates('key')[dc].describe(include='all').to_string())
G=pd.read_csv('inputs/foraging_group.csv'); print(G.head(3).to_string()); print(G.iloc[:,-1].value_counts().head(12))
def f(nm,s,x='finger',**k):
    d=s.groupby(['landscape_id','key']).agg(y=('q','mean')).reset_index().rename(columns={'landscape_id':'region'}); d=add_traits(d)
    try: r=pool(d,x,**k); print(f"{nm:44s}{x:7s} k{r['k']} sp{r['species']} +{r['positive']} rho {r['rho']:+.2f} P {r['p_shuffle']:.4f}/{r['p_tree']:.4f}")
    except Exception as e: print(nm,x,'not enough',e)
P=S[S.family=='Phyllostomidae']; inv=P.invertebrate_diet
f('all',S); f('Phyllostomidae',P)
for x in('finger','mass','wl'):
    f('Phyll, invert<=20 (plant eaters)',P[inv<=20],x); f('Phyll, invert<=50',P[inv<=50],x); f('Phyll, invert>50',P[inv>50],x)
f('plant eaters, finger|mass',P[inv<=20],ctrl=['mass'])
GEN={'artibeus','dermanura','uroderma','platyrrhinus','vampyressa','vampyriscus','vampyrodes','chiroderma','sturnira','mesophylla','ectophylla','carollia','rhinophylla','ametrida','sphaeronycteris','centurio','pygoderma'}
g=P.key.str.split('_').str[0]; fr=P[g.isin(GEN)]; f('fruit bats by genus',fr); f('fruit bats by genus | mass',fr,ctrl=['mass']); f('fruit bats by genus',fr,'mass')
f('tree-fruit tribe (no Carollia,Rhinophylla,Sturnira)',P[g.isin(GEN-{'carollia','rhinophylla','sturnira'})])
f('guild fruit only',P[P.guild=='fruit']); f('guild fruit | mass',P[P.guild=='fruit'],ctrl=['mass'])
print(sorted(set(g[P.guild=='fruit'])))
