"""python3 run.py > results/log.txt : is the floor set by the kind of sonar? See PLAN.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); T='../../database/tables/'; rng=np.random.default_rng(7); NB=9999; pd.set_option('display.width',220); pd.set_option('display.max_rows',200); G=lambda k:k.split('_')[0]
f=pd.read_csv('../ground_floor_v1/results/rows.csv'); f=f[(f.n>=3)&f.fam.notna()].copy(); t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); f['guild']=f.key.map(t.foraging_group); f['g']=f.key.map(G)
def typ(k,fam,gu):
    g=G(k)
    if fam=='Pteropodidae': return 'none'
    if fam in('Molossidae','Emballonuridae'): return 'open'
    if fam in('Rhinolophidae','Hipposideridae','Nycteridae','Megadermatidae','Rhinonycteridae') or k.startswith(('pteronotus_parnellii','pteronotus_rubiginosus','pteronotus_alitonus','pteronotus_mesoamericanus','pteronotus_mexicanus')): return 'clutter'
    if fam=='Phyllostomidae': return 'clutter+plants' if gu in('fruit','nectar') else 'clutter' if gu in('animal_glean','omnivore') else None
    if fam=='Vespertilionidae': return 'open' if gu=='aerial' and g not in('myotis','murina','kerivoula','harpiola','phoniscus') else 'clutter'
    return None
f['type']=[typ(*x) for x in zip(f.key,f.fam,f.guild)]; f=f[f.type.notna()]; f['line']=np.where(f.fam.isin(['Vespertilionidae','Phyllostomidae']),f.g,f.fam)
print('forests %d species %d'%(f.forest.nunique(),f.key.nunique())); S=f.groupby(['type','world','fam','key']).up.mean().reset_index(); print(S.groupby('type').up.agg(['size','mean','median',lambda v:(v<1/3).mean(),lambda v:(v>2/3).mean()]).round(2).to_string()); print(S.groupby(['type','world','fam']).up.agg(['size','mean']).round(2).to_string()); print(S[S.key.str.startswith('rousettus')|S.key.str.startswith('eonycteris')].round(2).to_string())
def st(ty):
    d=[];n=0
    for fo,ix in idx: 
        a=ty[ix]; y=u[ix]; c=y[a=='clutter']; o=y[(a=='none')|(a=='open')]
        if len(c) and len(o): d.append(c.mean()-o.mean())
    return np.mean(d),len(d),np.array(d)
q=f[f.type!='clutter+plants'].reset_index(drop=True); u=q.up.values; idx=[(k,np.array(v)) for k,v in q.groupby('forest').indices.items()]; o,n,d=st(q.type.values); ln=q.line.unique(); m=q.groupby('line').type.agg(lambda x:x.mode()[0]); z=[]
for _ in range(NB):
    p=dict(zip(ln,m.loc[ln].values[rng.permutation(len(ln))])); z.append(st(q.line.map(p).values)[0])
z=np.array(z); z=z[np.isfinite(z)]; print('\nMAIN clutter sonar minus (none or open) inside forests: %+.2f, lower in %d of %d forests, lines %d, P %.4f'%(o,(d<0).sum(),n,len(ln),(1+(np.abs(z)>=abs(o)).sum())/(len(z)+1)))
for a,b in(('clutter','none'),('clutter','open'),('open','none'),('clutter+plants','none'),('clutter','clutter+plants')):
    D=[(h[h.type==a].up.mean()-h[h.type==b].up.mean()) for _,h in f.groupby('forest') if (h.type==a).any() and (h.type==b).any()]; print('%-16s minus %-16s %+.2f  lower in %d of %d forests'%(a,b,np.mean(D) if D else np.nan,(np.array(D)<0).sum(),len(D)))
print('\nlines with clutter sonar (mean upper share, species):'); print(S[S.type=='clutter'].assign(line=np.where(S[S.type=='clutter'].fam.isin(['Vespertilionidae']),S[S.type=='clutter'].key.map(G),S[S.type=='clutter'].fam)).groupby(['world','line']).up.agg(['mean','size']).round(2).to_string()); S.to_csv('results/species.csv',index=False)
