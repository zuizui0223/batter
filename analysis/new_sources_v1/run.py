"""python3 run.py : the voice, bone and order results on sources found in the stored files (25 December 2026). Needs ../complete_v1, ../meta_v1, ../voice_bone_v1."""
import os,sys,itertools; ME=os.path.dirname(os.path.abspath(__file__)); src=open(ME+'/../complete_v1/recompute.py').read().split("F0=pd.read_csv")[0].replace("__file__","_f"); _f=ME+'/../complete_v1/recompute.py'; exec(src)
os.chdir(ME); import sqlite3; from scipy.stats import rankdata; rng=np.random.default_rng(2612)
eb=pd.read_csv('inputs/eurobatrait.csv'); acc=pd.read_csv('inputs/keys.csv').set_index('taxon_key').accepted_key if os.path.exists('inputs/keys.csv') else None
EB=np.log(eb[eb.trait=='call_bandwidth_khz'].groupby('accepted_key').value.median()); S=prep(pd.read_csv('../complete_v1/inputs/surveys.csv')); S.loc[S.bone_level>3,'bone']=np.nan; S['a']=S.taxon_key.map(acc); O=[]
def row(nm,r): O.append(dict(result=nm,**{c:r.get(c) for c in('k','species','positive','rho','lo','hi','I2','p_shuffle','p_tree')}))
def voice(nm,d,n=4999): row(nm,synth(sets(d)['REC'],'voice',n=n))
v=-S.a.map(EB); voice('voice: values used before',S); d=S.copy(); d['voice']=d.voice.fillna(v); voice('voice: species without a value filled from EuroBaTrait',d); d=S.copy(); d['voice']=v.where(v.notna(),d.voice); voice('voice: EuroBaTrait first, earlier value if missing',d); d=S.copy(); d['voice']=v; voice('voice: EuroBaTrait only (Europe)',d)
# Amazon counts without repeated files, and with every point
A=pd.read_csv('inputs/amazon_points.csv').dropna(subset=['accepted_key']); A['zone']=A.panel.str.split(', ').str[1]
def ama(z,c): x=A[A.zone.isin(z)].groupby(['accepted_key','layer_rank'])[c].sum().unstack(fill_value=0); return pd.DataFrame(dict(n=x[0]+x[1],q=x[1]/(x[0]+x[1])))
for nm,z,c in(('primary forest, repeated files left out',['primary forest'],'count_lo'),('all points, repeated files left out',['primary forest','secondary forest','edge'],'count_lo')):
    x=ama(z,c); d=S.copy(); m=(d.landscape_id=='BDFFP')&(d.method=='acoustic')&d.a.isin(x.index); d.loc[m,'q']=d.a[m].map(x.q); d.loc[m,'n']=d.a[m].map(x.n); voice('voice: Amazon '+nm,d,999); row('order, recordings: Amazon '+nm,repeat(sets(d)['REC'],n=999))
D3=eb[eb.trait.str.startswith('digit')].pivot_table(index=['accepted_key','source'],columns='trait',values='value').dropna(); D3=np.log(D3.digit3_mm/D3.digit5_mm).groupby('accepted_key').median(); b=S.a.map(D3)
for nm,f in(('species without a value filled from EuroBaTrait',lambda d:d.bone.fillna(b)),('EuroBaTrait only',lambda d:b)): d=S.copy(); d['bone']=f(d); row('bone, Europe recordings: '+nm,synth(sets(d)['EU'],'bone',n=4999))
row('bone, Europe recordings: values used before',synth(sets(S)['EU'],'bone',n=4999))
O=pd.DataFrame(O); O.to_csv('results/forests.csv',index=False); pd.set_option('display.width',240); print(O.round(3).to_string())
# species-level checks
def P(x,y):
    x,y=np.asarray(rankdata(x)),np.asarray(rankdata(y)); r=np.corrcoef(x,y)[0,1]; m=len(x); X=(x-x.mean())/x.std(); Y=(y-y.mean())/y.std()
    w=np.array([(X[list(p)]*Y).mean() for p in itertools.permutations(range(m))]) if m<=8 else np.array([(rng.permutation(X)*Y).mean() for _ in range(49999)]); return r,(np.abs(w)>=abs(r)-1e-9).mean() if m<=8 else ((np.abs(w)>=abs(r)-1e-9).sum()+1)/(len(w)+1),m
T=S.drop_duplicates('a').set_index('a'); old=np.exp(-pd.read_csv('../complete_v1/inputs/traits.csv').assign(a=lambda x:x.taxon_key.map(acc)).drop_duplicates('a').set_index('a').voice); fing=pd.read_csv('../complete_v1/inputs/traits.csv').assign(a=lambda x:x.taxon_key.map(acc)).drop_duplicates('a').set_index('a').bone.combine_first(D3); W=[]; band=np.exp(EB); pk=eb[eb.trait=='peak_frequency_khz'].groupby('accepted_key').value.median()
def t(nm,x,y,sg=1):
    j=pd.concat([x,y],axis=1,join='inner',keys=['x','y']).dropna(); r,p,m=P(sg*j.x,j.y); W.append(dict(test=nm,rho=round(r,3),p=round(p,4),species=m))
M=pd.read_csv('inputs/masts.csv').set_index('accepted_key'); hs=~M.index.str.startswith('rhinolophus')
for nm,x in(('band measured in the same study',M.roemer_band),('band used in the synthesis',old),('band from other studies (EuroBaTrait)',band),('peak frequency (EuroBaTrait)',pk)): t('towers: '+nm,x,M.share_high,-1); t('towers, no horseshoe bats: '+nm,x,M.share_high[hs],-1)
G=pd.read_csv('inputs/drone.csv').dropna(subset=['accepted_key'])
def up(g): x=g.groupby(['accepted_key','layer_rank'])['count'].sum().unstack(fill_value=0); x=x[(x[0]+x[1])>=10]; return x[1]/(x[0]+x[1])
for nm,x,s in(('band from other studies',band,-1),('band used in the synthesis',old,-1),('finger ratio',fing,1),('peak frequency',pk,-1)): t('104 m above ground: '+nm,x,up(G),s)
for z in('forest','meadow','waterbody'): t(f'104 m, {z}: band from other studies',band,up(G[G.panel.str.endswith(z)]),-1)
t('104 m against towers',M.share_high,up(G)); t('Amazon: primary against secondary forest',ama(['primary forest'],'count_lo').q,ama(['secondary forest'],'count_lo').q); t('towers: finger ratio',fing,M.share_high)
W=pd.DataFrame(W); W.to_csv('results/species.csv',index=False); print(W.to_string())
