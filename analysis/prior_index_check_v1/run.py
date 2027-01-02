"""python3 run.py > results/log.txt : repeats the height tests without the 48 European masts (Roemer et al. 2019) and compares our D3/D5 with their index (D3+forearm)/D5. Exploratory, 2027-01-01, no plan fixed beforehand."""
import os,sys,io,contextlib
H=os.path.dirname(os.path.abspath(__file__)); W=os.path.join(H,'../trait_niche_map_v1'); os.chdir(W)
g={'__name__':'x','__file__':W+'/run.py'}
exec(compile(open('run.py').read(),W+'/run.py','exec'),g)
os.chdir(W); pd,np=g['pd'],g['np']; U,PLX=g['U'],g['PLX']
C=PLX['C']; print('above canopy regions',C.groupby('region').key.nunique().to_dict())
v=pd.read_csv('../../database/tables/trait_values.csv.gz',low_memory=False)
R=v[v.trait.isin(['forearm_mm','digit3_mm','digit5_mm'])]
m=R.groupby(['accepted_key','trait']).value.median().unstack()
x=pd.DataFrame(index=U.index); x['family']=U.family
bones=m.dropna().reindex(U.index)
x['ari']=np.log((bones.digit3_mm+bones.forearm_mm)/bones.digit5_mm); x['fr_raw']=np.log(bones.digit3_mm/bones.digit5_mm); x['fa5']=np.log(bones.forearm_mm/bones.digit5_mm)
ok=x.ari.notna()&U.finger.notna(); print('species with D3 D5 FA',ok.sum())
x['finger_same']=U.finger.where(ok); x['voice_low']=U.voice_low; x['finger_all']=U.finger; x['aspect_true']=U.aspect; x['loading']=U.loading
bw=pd.read_csv('../../database/tables/traits.csv.gz').set_index('accepted_key').call_bandwidth_khz
x['narrow']=-np.log(bw.where(bw>0)).reindex(U.index).where(U.voice_low.notna())
g['TRN'][:]=['voice_low','narrow','finger_all','finger_same','ari','fa5','aspect_true','loading']
def go(lab,nb=4999):
    A,_=g['matrix'](x,NB=nb); print('\n##',lab); print(A[A.axis.isin(['in_forest','above_canopy','food_height','rain'])][['trait','axis','rho','species','strata','positive','P']].round(4).to_string(index=False)); return A
A=go('all regions')
keep=C.copy(); mast=['Towers, Europe']; print('mast region:',mast)
if mast:
    PLX['C']=keep[~keep.region.isin(mast)]; g['PLX']['C']=PLX['C']; go('without the 48 masts')
    PLX['C']=keep[keep.region.isin(mast)]; g['PLX']['C']=PLX['C']; go('the 48 masts alone')
PLX['C']=keep; g['PLX']['C']=keep
# same species, finger ratio against the paper's index: bootstrap of genera
from scipy.stats import rankdata
def pooled(col,d,sel):
    W=n=0; z=0
    for _,q in d.groupby('region'):
        q=q[q.key.isin(sel.index)]; a=x[col].reindex(q.key).values; y=q.y.values.astype(float); w_=sel.reindex(q.key).values
        o=np.isfinite(a)&np.isfinite(y); a,y,w_=a[o],y[o],w_[o]
        i=np.repeat(np.arange(len(a)),w_.astype(int))
        if len(a)<4 or len(set(i))<4 or len(set(a[i]))<3 or len(set(y[i]))<3: continue
        r=np.corrcoef(rankdata(a[i]),rankdata(y[i]))[0,1]; w=len(set(i))-3
        z+=w*np.arctanh(np.clip(r,-.95,.95)); W+=w
    return np.tanh(z/W) if W else np.nan
IN=g['IN']; ks=pd.Index(sorted(set(IN.key)&set(x.index[ok]))); gen=np.array([k.split('_')[0] for k in ks]); G=np.unique(gen); rng=np.random.default_rng(3)
one=pd.Series(1,index=ks); o=[pooled(c,IN,one) for c in('finger_same','ari')]; B=[]
for _ in range(2000):
    c=np.bincount(rng.integers(0,len(G),len(G)),minlength=len(G)); s=pd.Series(c[np.searchsorted(G,gen)],index=ks); s=s[s>0]; B.append(pooled('finger_same',IN,s)-pooled('ari',IN,s))
print('\nin forest, same species',len(ks),'finger %.2f index %.2f difference %.2f [%.2f, %.2f]'%(o[0],o[1],o[0]-o[1],*np.nanpercentile(B,[2.5,97.5])))
import json
r=pd.DataFrame(json.load(open('../complete_v1/inputs/VP8_INPUT.json'))['roemer']); from scipy.stats import spearmanr
print('their index against (D3+FA)/D5: largest difference %.3f; rank correlation with D3/D5 %.3f, %d species'%(((r.D3+r.FA)/r.D5-r.ARI).abs().max(),spearmanr(r.ARI,r.D3/r.D5)[0],len(r)))
