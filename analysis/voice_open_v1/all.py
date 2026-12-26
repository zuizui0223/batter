"""python3 all.py : the secondary, exploratory tests of PLAN.md"""
from lib import *
A=pd.read_csv('results/main_rows.csv')[['region','key','n','y']]; A['kind']=A.region.map({'Cansiglio':'gap','Cevennes':'gap','Germany':'open land','France':'open land'}); A['how']='recorder'; A['new']=1; B=pd.read_csv('inputs/openness_known.csv')[['region','key','n','y','kind','how']]; B['new']=0; D=add_traits(pd.concat([A,B],ignore_index=True)); D.to_csv('results/all_rows.csv',index=False); R=[]
def go(nm,d,x='V',**k):
    try: r=pool(d,x,**k)
    except ValueError: return
    R.append(dict(test=nm,trait=x,**{a:b for a,b in r.items()})); print(f"{nm[:58]:58s} {x:7s} k{r['k']:2d} sp{r['species']:3d} +{r['positive']:2d} rho {r['rho']:+.2f} P {r['p_shuffle']:.4f}/{r['p_tree']:.4f}",r['regions'] if k.get('show',0) else '')
for x in('V','peak','band','dur'):
    go('new regions',D[D.new==1],x); go('gaps inside forest, all',D[D.kind=='gap'],x); go('open land, all',D[D.kind=='open land'],x); go('above the canopy, all',D[D.kind=='above canopy'],x); go('gaps + above canopy (open air at a forest)',D[D.kind!='open land'],x); go('everything',D,x)
print([ (r['test'],r['regions']) for r in R if r['trait']=='V'][1:4])
go('seen by eye only',D[D.how=='eye']); go('by recorder only',D[D.how=='recorder'])
for c in(['mass'],['finger'],['mass','finger']):
    for nm,s in(('gaps + above canopy',D[D.kind!='open land']),('everything',D)): go(nm+' | '+'+'.join(c),s,ctrl=c)
for nm,s in(('gaps + above canopy',D[D.kind!='open land']),('everything',D)): go(nm+', finger ratio',s,'finger'); go(nm+', finger ratio | voice',s,'finger',ctrl=['V']); go(nm+', wing loading',s,'wl'); go(nm+', voice | wing loading',s,ctrl=['wl'])
pd.DataFrame(R).to_csv('results/secondary.csv',index=False)
