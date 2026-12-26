"""python3 run.py : every main result on one scale - one Spearman per forest, pooled by Fisher z; the same traits asked of the same groups. Exploratory; all data had been seen."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE)
N=9999; kk=K_.drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S=pd.read_csv('../complete_v1/inputs/surveys.csv'); S['key']=S.taxon_key.map(kk).fillna(S.taxon_key); S=S[S.landscape_id!='Greensboro'].copy(); S['region']=S.landscape_id
S.loc[S.bone_level>3,'bone']=np.nan; S['low']=S.peak  # surveys.csv stores minus log peak frequency
def tidy(s,reg='region'):
    a=dict(y=('q','mean'),finger=('bone','first'),mass=('mass','first'),wl=('wl','first'),low=('low','first'),family=('family','first'),hd=('high_duty','first')); d=s.groupby([reg,'key']).agg(**a).reset_index().rename(columns={reg:'region'}); return d
cap=S[S.method=='capture']; ph=cap[cap.family=='Phyllostomidae']; rec=S[(S.method=='acoustic')&(S.invertebrate_diet.fillna(100)>=90)&~S.high_duty]
nr=pd.read_csv('../voice_open_v1/results/no_recorder_rows.csv').rename(columns={'peak':'low'}); al=pd.read_csv('../voice_open_v1/results/all_rows.csv').rename(columns={'peak':'low'}); mr=pd.read_csv('../voice_open_v1/results/main_rows.csv').rename(columns={'peak':'low'})
A=S.copy(); A['region']=A.landscape_id+' '+A.method; NP=A[A.family!='Phyllostomidae']; fr=ph[ph.guild=='fruit']; aer=nr[~nr.key.str.startswith(('nyctophilus','myotis'))]
def one(block,group,d,x,ctrl=None,label=None):
    try: r=pool(d,x,n=N,ctrl=ctrl)
    except (ValueError,IndexError,ZeroDivisionError): return dict(block=block,group=group,trait=x,held='+'.join(ctrl or []),k=0)
    c=len(ctrl or []); z=np.arctanh([v[0] for v in r['regions'].values()]); w=np.array([max(v[1]-3-c,1) for v in r['regions'].values()],float)/1.06; k=len(z)
    if k>1:
        m=(w*z).sum()/w.sum(); Q=(w*(z-m)**2).sum(); t2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())); W=1/(1/w+t2); m=(W*z).sum()/W.sum(); se=max(np.sqrt((W*(z-m)**2).sum()/(k-1)/W.sum()),np.sqrt(1/W.sum())); q=TD.ppf(.975,k-1); lo,hi=np.tanh([m-q*se,m+q*se])
    else: lo=hi=np.nan
    return dict(block=block,group=group,trait=x,held='+'.join(ctrl or []),k=k,species=r['species'],positive=r['positive'],rho=r['rho'],lo=lo,hi=hi,p_shuffle=r['p_shuffle'],p_tree=r['p_tree'])
R=[]; G={'Phyllostomidae, nets':tidy(ph),'Phyllostomidae, fruit-eaters, nets':tidy(fr),'insect-eaters, nets and sight':nr,'insect-eaters, recorders inside forest':tidy(rec)}
for g,d in G.items():
    for x in('finger','low','mass','wl'): R.append(one('matrix',g,d,x))
    for x in('finger','low'): R.append(one('matrix',g,d,x,['mass']))
    R.append(one('matrix',g,d,'mass',['low' if 'insect' in g else 'finger'])); R.append(one('matrix',g,d,'finger',['low'])); R.append(one('matrix',g,d,'low',['finger']))
R.append(one('bone','all families, all methods',tidy(A),'finger')); R.append(one('bone','without Phyllostomidae',tidy(NP),'finger'))
R.append(one('voice','aerial hunters, nets and sight',aer,'low')); 
for g,k in(('above the canopy','above canopy'),('gaps at ground level','gap'),('open land','open land')): R.append(one('voice',g,al[al.kind==k],'low'))
R.append(one('voice','planned test, four unused regions',mr,'low')); R.append(one('voice','planned test, combined axis',mr,'V'))
R=pd.DataFrame(R); R.to_csv('results/one_scale.csv',index=False); pd.set_option('display.width',250); print(R.round(3).to_string())
