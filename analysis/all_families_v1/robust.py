"""python3 robust.py : the all-family bone result under harder conditions."""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open('run.py').read().split("f1=add(")[0].replace("F.to_csv('results/finger_values.csv',index=False)","0"))
NP=ALL[ALL.family!='Phyllostomidae']; R=[]
def go(nm,d,L=3):
    try: r=synth(withb(d,L),'bone',n=4999); R.append(dict(test=nm,forests=r['k'],species=r['species'],positive=r['positive'],rho=r['rho'],lo=r['lo'],hi=r['hi'],p_shuffle=r['p_shuffle'],p_tree=r['p_tree']))
    except Exception as e: R.append(dict(test=nm,rho=np.nan,note=repr(e)[:40]))
go('non-phyllostomids',NP); go('10+ records',NP[NP.n>=10]); go('without Molossidae',NP[NP.family!='Molossidae']); go('Vespertilionidae only',NP[NP.family=='Vespertilionidae']); go('without Myotis',NP[~NP.taxon_key.str.startswith('myotis')]); go('without forests of the 31 used before for bone',NP[~NP.landscape_id.str.contains('Amana|Nouragues|Redwood')]); go('Europe only',NP[NP.landscape_id.str.contains('Aargau|Apennines|Bavarian|Belarus|Limousin|Thayatal')]); go('aerial hawkers only',NP[NP.guild=='aerial']); go('Pteropodidae only, all levels',NP[NP.family=='Pteropodidae'],4)
for l in sorted(set(NP.landscape_id)): 
    if l in set(synth(withb(NP,3),'bone',null=False)['F'].forest): go('  drop '+l,NP[NP.landscape_id!=l])
R=pd.DataFrame(R); R.to_csv('results/robustness.csv',index=False); print(R.round(3).to_string())
