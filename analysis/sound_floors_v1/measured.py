"""python3 measured.py > results/measured.txt : see PLAN2.md"""
import os,sys,io,contextlib; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1'))
with contextlib.redirect_stdout(io.StringIO()): from lib import *
os.chdir(HERE); D_='../../database/tables/'; pd.set_option('display.width',220); pd.set_option('display.max_rows',300); G=lambda k:k.split('_')[0]
t=pd.read_csv(D_+'traits.csv.gz').set_index('accepted_key'); FAM=pd.read_csv(D_+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family
hd=lambda k:FAM.get(k) in HD or k.startswith(('pteronotus_parnellii','pteronotus_rubiginosus','pteronotus_alitonus','pteronotus_mesoamericanus','pteronotus_mexicanus','pteronotus_portoricensis'))
def prep(f):
    f=f.copy(); f['fam']=f.key.map(FAM); 
    for c,n in(('call_duration_ms','dur'),('call_bandwidth_khz','band'),('peak_frequency_khz','peak'),('mass_g','mass')): f[n]=np.log(f.key.map(t[c]).where(lambda x:x>0))
    f['hd']=f.key.map(hd); return f
c=pd.read_csv('../ground_floor_v1/results/rows.csv').rename(columns={'forest':'region','up':'y'}); c=prep(c[c.n>=3]); s=pd.read_csv(D_+'forest_species.csv.gz',low_memory=False); a=s[(s.method=='acoustic')&s.accepted_key.notna()&s.upper_share.notna()].copy(); a=a[(a.records>=5)|(a.landscape_id=='Limousin')]; a=a.groupby(['landscape_id','accepted_key']).agg(y=('upper_share','mean'),n=('records','sum')).reset_index().rename(columns={'landscape_id':'region','accepted_key':'key'}); a=prep(a)
E=lambda d:d[(d.fam!='Pteropodidae')&~d.hd]
def line(l,d,x='dur',**k):
    try: r=pool(E(d),x,minn=5,**k); print('%-46s forests %2d species %3d  rho %+.2f  positive %d/%d  P shuffle %.4f tree %.4f'%(l,r['k'],r['species'],r['rho'],r['positive'],r['k'],r['p_shuffle'],r['p_tree'])); return r
    except Exception as e_: print('%-46s not possible (%s)'%(l,type(e_).__name__))
print('## MAIN call length against height inside forests'); r1=line('1 nets',c); r2=line('2 recordings',a); p=[max(r['p_shuffle'],r['p_tree']) for r in(r1,r2)]; q=sorted(p); print('Holm: nets %.4f, recordings %.4f'%tuple(min(1,2*x) if x==q[0] else min(1,max(2*q[0],x)) for x in p)); print(r1['regions']); print(r2['regions'])
print('\n## checks'); 
for l,d in(('nets',c),('recordings',a)):
    line(l+', body mass out',d,ctrl=['mass']); line(l+', leaf-nosed only',d[d.fam=='Phyllostomidae']); line(l+', without leaf-nosed',d[d.fam!='Phyllostomidae']); line(l+', 10+ records',d[d.n>=10]); line(l+', call pitch (low = +)',d.assign(peak=-d.peak),'peak'); line(l+', bandwidth (narrow = +)',d.assign(band=-d.band),'band'); line(l+', call length, pitch out',d,ctrl=['peak'])
z=c[c.key.map(t.foraging_group).isin(['fruit','nectar'])]; line('nets, fruit and nectar eaters',z); line('nets, animal eaters',c[~c.index.isin(z.index)])
print('\n## two kinds of call by measured length (species means)')
for l,d in(('nets',c),('recordings',a)):
    S=d.groupby('key').agg(y=('y','mean'),fam=('fam','first'),dur=('dur','first'),hd=('hd','first')); S['ms']=np.exp(S.dur); S['diet']=np.where(S.index.map(t.foraging_group).isin(['fruit','nectar']),'plants','animals')
    for cut in(5,3,4,7):
        S['kind']=np.where(S.fam=='Pteropodidae','no larynx sonar',np.where(S.hd,'long constant tone',np.where(S.ms.isna(),'not measured',np.where(S.ms<=cut,'short','long')))); g=S.groupby('kind').y.agg(['size','mean']); print(l,'cut %d ms:'%cut,'; '.join('%s %d spp %.0f%%'%(k,r['size'],100*r['mean']) for k,r in g.iterrows()))
    S['kind']=np.where(S.ms<=5,'short','long'); q=S[S.ms.notna()&~S.hd&(S.fam!='Pteropodidae')]; print(q.groupby(['kind','fam','diet']).y.agg(['size','mean']).round(2).to_string())
    d=E(d); d=d[d.dur.notna()].assign(k=lambda x:np.exp(x.dur)<=5); w=[(h[h.k].y.mean()-h[~h.k].y.mean()) for _,h in d.groupby('region') if h.k.any() and (~h.k).any()]; print(l,'short minus long in the same forest: %+.2f, lower in %d of %d'%(np.mean(w),(np.array(w)<0).sum(),len(w)))
c.to_csv('results/nets.csv',index=False); a.to_csv('results/recordings.csv',index=False)
