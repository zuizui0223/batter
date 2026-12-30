"""python3 run.py : see PLAN.md"""
import os,io,contextlib; HT=os.path.dirname(os.path.abspath(__file__)); os.chdir(os.path.join(HT,'../macro_vertical_food_v1')); src=open('bats_only.py').read()
with contextlib.redirect_stdout(io.StringIO()): exec(src.split("for nm,D in(('all',s)")[0])
os.chdir(HT); HDS=L.HDS; HD=L.HD; pd.set_option('display.width',250)
d=pd.read_csv('../three_factors_v1/inputs/diet_order_profiles.csv.gz'); d=d[(d.domain=='arthropod')&(d.resolution=='order')]; P=d.pivot_table(index=['accepted_key','dataset'],columns='prey_label',values='study_equal_weight_share',aggfunc='sum').fillna(0); P=P.div(P.sum(1),axis=0).groupby('accepted_key').mean(); P=P[(P>0).sum(1)>=2]
D=pd.DataFrame(index=P.index); D['family']=fam.reindex(D.index); D['inv']=t.diet_invertebrate_pct.reindex(D.index); D['low']=-np.log(t.peak_frequency_khz.reindex(D.index)); D['dur']=np.log(t.call_duration_ms.reindex(D.index)); D['finger']=np.log(t.digit3_over_digit5.reindex(D.index)); D['mass']=np.log(t.mass_g.reindex(D.index)); D['beetle']=P.Coleoptera; D['fly']=P.Diptera; D['moth']=P.Lepidoptera; D['cf']=D.family.isin(HD)|D.index.isin(HDS); D=D[D.inv>=70]; D.to_csv('results/species.csv'); print('species',len(D),'families',D.family.nunique(),'with voice, not CF',(D.low.notna()&~D.cf).sum(),'with finger',(D.finger.notna()&~D.cf).sum())
def part(q,a,b,c):
    r=lambda v:rankdata(v); C_=np.c_[np.ones(len(q)),r(q[c])]; f=lambda v:v-C_@np.linalg.lstsq(C_,v,rcond=None)[0]; return np.corrcoef(f(r(q[a])),f(r(q[b])))[0,1]
def T(D,a,b,N=9999): z=rho(D.assign(value=D[b])[['family','value',a]],a,N); return z
A=D[~D.cf]; out=[]
for nm,Q in(('main: CF bats out',A),('CF bats in',D),('voice and finger both known',A.dropna(subset=['low','finger']))):
    for a in('low','finger','dur','mass'):
        for b in('beetle','fly','moth'):
            try: z=T(Q,a,b,9999 if nm[0]=='m' else 1999); out.append(dict(sample=nm,food=b,**z))
            except ZeroDivisionError: pass
O=pd.DataFrame(out); print(O.round(4).to_string()); O.to_csv('results/tests.csv',index=False)
m=O[(O['sample']=='main: CF bats out')&O.trait.isin(['low','finger'])&O.food.isin(['beetle','fly'])]; p=m.P.values; i=p.argsort(); h=np.zeros(4); k=0
for x,y in enumerate(i): k=max(k,min(1,p[y]*(4-x))); h[y]=k
print('\nMAIN'); print(m.assign(Holm=h)[['trait','food','rho','P_shuffle','P_tree','P','Holm','by_family']].round(4).to_string())
v=A[A.family=='Vespertilionidae'].dropna(subset=['low','mass']); print('Vespertilionidae, mass held equal: low voice vs beetle %.2f fly %.2f (n %d)'%(part(v,'low','beetle','mass'),part(v,'low','fly','mass'),len(v)))
u=A.dropna(subset=['low']); print('families mixed: low voice vs beetle %.2f fly %.2f moth %.2f (n %d)'%(*[np.corrcoef(rankdata(u.low),rankdata(u[b]))[0,1] for b in('beetle','fly','moth')],len(u)))
