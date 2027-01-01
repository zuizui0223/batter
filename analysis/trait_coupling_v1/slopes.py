"""python3 slopes.py : height change per doubling of call wavelength and per 10% digit ratio, in each group on the same units"""
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from run import *
S=pd.read_csv('../complete_v1/inputs/surveys.csv'); kk=K_.drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S['key']=S.taxon_key.map(kk).fillna(S.taxon_key); S=S[(S.landscape_id!='Greensboro')&~S.high_duty&~S.key.isin(HDS)].rename(columns={'landscape_id':'region','q':'y'}); XX=pd.read_csv('../voice_open_v1/results/no_recorder_rows.csv'); hd=HD|{'Pteropodidae'}
low=-np.log2(t.peak_frequency_khz.dropna()); bone=D.ratio.dropna()/np.log(1.1); mass=np.log2(t.mass_g.dropna()); a=lambda s:s.groupby(['region','key']).agg(y=('y','mean'),family=('family','first')).reset_index(); cap=S.method=='capture'
G={'Phyllostomidae, nets':a(S[cap&(S.family=='Phyllostomidae')]),'insect-eaters, nets and sight':a(pd.concat([S[cap&~S.family.isin(hd|{'Phyllostomidae'})&(S.invertebrate_diet.fillna(100)>=90)][['region','key','y','family']],XX[['region','key','y','family']]])),'insect-eaters, recorders':a(S[~cap&~S.family.isin(hd)&(S.invertebrate_diet.fillna(100)>=90)])}
def est(d,cols):
    A_=[];Y=[]
    for _,h in d.groupby('region'):
        if len(h)<2: continue
        X=h[cols].values; w=1/np.sqrt(len(h)); A_.append((X-X.mean(0))*w); Y.append((h.y.values-h.y.mean())*w)
    A_,Y=np.vstack(A_),np.concatenate(Y); return np.linalg.lstsq(A_,Y,rcond=None)[0][0]
def full(nm,d,cols):
    d=d.assign(low=d.key.map(low),bone=d.key.map(bone),mass=d.key.map(mass)).dropna(subset=cols); d=d[d.groupby('region').key.transform('size')>=2]; o=est(d,cols); se=[]
    for u in('region','key'): j=np.array([est(d[d[u]!=v],cols) for v in d[u].unique()]); n=len(j); se.append((np.sqrt((n-1)/n*((j-j.mean())**2).sum()),n))
    s,n=max(se); n=min(x[1] for x in se); q=TD.ppf(.975,n-1); print(f"{nm:42s} {'+'.join(cols):16s} {o:+.3f} [{o-q*s:+.3f}, {o+q*s:+.3f}] forests {d.region.nunique()} species {d.key.nunique()}"); return o,s,n
print('change in the share of upper-layer use'); r={}
for nm,d in G.items():
    r[nm,'low']=full(nm,d,['low']); full(nm,d,['low','mass']); r[nm,'bone']=full(nm,d,['bone']); full(nm,d,['bone','mass'])
    f_=t.peak_frequency_khz.reindex(d.key).values; 
    if 'insect' in nm: full(nm+', 37-98 kHz',d[(f_>=37)&(f_<=98)],['low'])
for x in('low','bone'):
    a_,s1,n1=r['Phyllostomidae, nets',x]
    for nm in list(G)[1:]: b_,s2,n2=r[nm,x]; s=np.hypot(s1,s2); q=TD.ppf(.975,min(n1,n2)-1); print(f'difference in {x} slope, {nm} minus Phyllostomidae {b_-a_:+.3f} [{b_-a_-q*s:+.3f}, {b_-a_+q*s:+.3f}]')
