"""python3 check_wing.py > results/wing_check.txt : after seeing T2b (P=.040, Holm .12). Exploratory checks of the wing-shape clue."""
import numpy as np,pandas as pd
T='../../database/tables/'; v=pd.read_csv(T+'trait_values.csv.gz',low_memory=False); v=v[v.source.str.contains('Crane')&(v.value>0)].copy(); e=v.note.astype(str).str.extract(r'(study \d+), ([^,]+), ([^,]*), (.*)'); v['study'],v['country'],v['sex'],v['area']=e[0],e[1].str.strip(),e[2],e[3]
v['country']=v.country.replace({'Jamacia':'Jamaica','Austrailia':'Australia','Swaziland':'Eswatini','Scotland':'United Kingdom','USA':'United States'}); cl=pd.read_csv(T+'country_list.csv.gz'); v=v[v.country.isin(set(cl.country))]; pres=cl.groupby('country').accepted_key.agg(set); tr=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); fam=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family
gen=lambda k:k.split('_')[0]
def res(M,gs):
    D=np.concatenate([pd.get_dummies(pd.Series(g)).values.astype(float) for g in gs],1); U,S,_=np.linalg.svd(D,full_matrices=False); U=U[:,S>1e-9*S[0]]; return M-U@(U.T@M)
def go(label,trait,col,second='country',drop=None,placebo=False,NB=9999,seed=4,keep=None,loo=False):
    q=v[v.trait==trait].assign(y=lambda a:np.log(a.value)); q=q if keep is None else q[keep(q)]; q=q.groupby(['accepted_key','country']+([second] if second!='country' else [])).y.mean().reset_index(); x=np.log(tr[col].dropna()); x=x[np.isfinite(x)]
    if drop: q=q[q.country!=drop]
    if loo:  # typical value of the focal species without this source's rows is not available for all; use genus-centred rank sign only
        pass
    h=np.sqrt(x.groupby(pd.Series({k:gen(k) for k in x.index})).var(ddof=1).dropna().mean()); F=[]
    for k,c in zip(q.accepted_key,q.country):
        if k not in x.index: F.append(np.nan); continue
        o=[j for j in pres[c] if j!=k and j in x.index and ((gen(j)!=gen(k) and fam.get(j)==fam.get(k)) if placebo else gen(j)==gen(k))]; z=x[k]-x[o].values if o else np.array([]); F.append(float((np.sign(z)*np.exp(-np.abs(z)/h)).sum()))
    q['F']=F; q=q.dropna()
    while True:
        m=len(q); q=q[q.groupby('accepted_key').country.transform('size')>1]; q=q[q.groupby(second).accepted_key.transform('size')>1]
        if len(q)==m: break
    q=q.reset_index(drop=True); R=res(np.c_[q.F,q.y],[q.accepted_key.values,q[second].values]); f,e_=R.T; ss=(f*f).sum()
    if ss<1e-9: print(label,'no variation'); return
    b=f@e_/ss; r=np.random.default_rng(seed); idx=[np.where(q.accepted_key==k)[0] for k in q.accepted_key.unique()]; z=[]
    for _ in range(NB):
        p=e_.copy()
        for i in idx: p[i]=e_[r.permutation(i)]
        z.append(f@p/ss)
    G=q.accepted_key.map(gen); jk=[]
    for g in G.unique():
        s=q[G!=g]; A=res(np.c_[s.F,s.y],[s.accepted_key.values,s[second].values]); jk.append((A[:,0]@A[:,1])/max((A[:,0]**2).sum(),1e-12))
    jk=np.array(jk); m=len(jk); se=np.sqrt((m-1)/m*((jk-jk.mean())**2).sum()); print(f'{label:46s} beta {b:+.4f} [{b-2*se:+.3f},{b+2*se:+.3f}] P {(1+(np.abs(z)>=abs(b)-1e-15).sum())/(NB+1):.4f} species {q.accepted_key.nunique()} rows {len(q)} {second} {q[second].nunique()} drop-one genus {jk.min():+.4f}..{jk.max():+.4f}')
go('aspect ratio, country effects','aspect_ratio','aspect_ratio'); go('aspect ratio, study effects','aspect_ratio','aspect_ratio',second='study')
go('aspect ratio, competitors: other genera, family','aspect_ratio','aspect_ratio',placebo=True)
for c in('South Africa','Mexico','Australia','China','Canada'): go('aspect ratio without '+c,'aspect_ratio','aspect_ratio',drop=c)
go('wing loading, country effects','wing_loading_N_m2','wing_loading_N_m2'); go('wing loading, study effects','wing_loading_N_m2','wing_loading_N_m2',second='study'); go('forearm, country effects','forearm_mm','forearm_mm')
print(v[v.trait=='aspect_ratio'].area.value_counts().head(8).to_dict())
