"""python3 voice_age.py > results/voice_age.txt : see PLAN3.md"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); from scipy.stats import rankdata,spearmanr; src=open('../trait_niche_map_v1/run.py').read(); T='../../database/tables/'; rng=np.random.default_rng(61); NB=9999; G=lambda k:k.split('_')[0]
import sys,io,contextlib
ns={'__file__':os.path.abspath('../trait_niche_map_v1/run.py'),'__name__':'x'}; here=os.getcwd(); cutat=src.index('cm.cov_of') if 'cm.cov_of' in src else None
sys.path.insert(0,os.path.abspath('../voice_open_v1')); 
with contextlib.redirect_stdout(io.StringIO()): exec('from lib import *',ns)
os.chdir(here); cm=ns['cm']; back=ns['back']
FAM=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family; t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); ls=pd.read_csv('../map3d_check/lists.csv.gz'); ss=pd.read_csv('../map3d_check/species.csv.gz').set_index('taxon_id').species; nm=pd.read_csv(T+'species_names.csv.gz').drop_duplicates('name_in_source').set_index('name_in_source').accepted_key; RG={}
for c,q in zip(ls.id,ls.taxa.astype(str)):
    for i in q.replace(';',' ').replace(',',' ').split(): RG.setdefault(nm.get(ss[int(i)],ss[int(i)]),set()).add(c)
RG={k:v for k,v in RG.items() if isinstance(k,str)}; ro=lambda a,b:len(RG[a]&RG[b])/min(len(RG[a]),len(RG[b])) if a in RG and b in RG else np.nan
def vt(lab,keys,tr='peak_frequency_khz',ctl=('mass_g',),seed=0):
    d=[k for k in keys if k in RG and len(RG[k])>=3 and np.isfinite(t[tr].get(k,np.nan)) and all(np.isfinite(t[c].get(k,np.nan)) for c in ctl)]; v=np.log(t.loc[d,tr].values.astype(float)); K=cm.cov_of(np.array([back.get(k,k) for k in d])); g=np.array([G(k) for k in d]); i,j=np.triu_indices(len(d),1); m=g[i]==g[j]; i,j=i[m],j[m]
    if len(i)<20: print(lab,'too few',len(i)); return
    o=np.array([ro(d[a],d[b]) for a,b in zip(i,j)]); C=np.column_stack([np.ones(len(i)),rankdata(K[i,j])]+[rankdata(np.abs(np.log(t.loc[d,c].values.astype(float))[i]-np.log(t.loc[d,c].values.astype(float))[j])) for c in ctl]+[(g[i]==x).astype(float) for x in sorted(set(g[i]))[1:]]); H=lambda y:y-C@np.linalg.lstsq(C,y,rcond=None)[0]; y=H(rankdata(o)); r=lambda v:np.corrcoef(H(rankdata(np.abs(v[i]-v[j]))),y)[0,1]; obs=r(v); ix=[np.where(g==x)[0] for x in sorted(set(g))]; z=[]; rr=np.random.default_rng(seed)
    for _ in range(NB):
        w=v.copy()
        for q in ix: w[q]=v[rr.permutation(q)]
        z.append(r(w))
    z=np.array(z); a=np.abs(v[i]-v[j]); print('%-46s species %3d pairs %4d genera %2d: partial rho %+.3f (null %+.3f) P %.4f | mean gap sharing range (.25+) %.3f (n %d), none shared %.3f (n %d)'%(lab,len(d),len(i),len(set(g[i])),obs,z.mean(),(1+(np.abs(z-z.mean())>=abs(obs-z.mean())-1e-12).sum())/(NB+1),a[o>=.25].mean(),(o>=.25).sum(),a[o==0].mean(),(o==0).sum()))
hd=('Rhinolophidae','Hipposideridae','Rhinonycteridae'); K_=[k for k in t.index if FAM.get(k) in hd]; print('## 1 voice'); vt('MAIN horseshoe and leaf-nosed (Old World)',K_); vt('Rhinolophus',[k for k in K_ if G(k)=='rhinolophus']); vt('Hipposideridae',[k for k in K_ if FAM.get(k)=='Hipposideridae']); vt('same, body mass as the trait',K_,'mass_g',('peak_frequency_khz',))
low=[k for k in t.index if FAM.get(k) not in hd and FAM.get(k) not in('Phyllostomidae','Pteropodidae')]; vt('other insect-eating families',low); vt('leaf-nosed (New World)',[k for k in t.index if FAM.get(k)=='Phyllostomidae'])
print('\n## 2 sisters'); s=pd.read_csv(T+'sister_species.csv.gz'); s['o']=[ro(a,b) for a,b in zip(s.a_accepted,s.b_accepted)]; q=s.dropna(subset=['o','age_ma']); print('age against overlap rho %.2f P %.3f n %d'%(*spearmanr(q.age_ma,q.o),len(q))); print(q.groupby(pd.cut(q.age_ma,[0,1,2,4,30])).o.agg(['size','mean','median',lambda v:(v==0).mean(),lambda v:(v>.5).mean()]).round(2).to_string())
for f,h in q.groupby('family'):
    if len(h)>=10: print('  ',f,len(h),'rho %.2f P %.2f'%spearmanr(h.age_ma,h.o))
SIS={frozenset(x) for x in zip(s.a_accepted,s.b_accepted)}; N=pd.read_csv('results/coliving_pairs.csv'); c=N[N.same]; gen=sorted({G(a) for a in c.a}); pool=[k for k in RG if G(k) in gen and isinstance(FAM.get(k),str)]; P=[(a,b) for x in gen for i,a in enumerate(sorted(k for k in pool if G(k)==x)) for b in sorted(k for k in pool if G(k)==x)[i+1:]]; P=[p for p in P if ro(*p)>=.25]; W=pd.DataFrame(P,columns=['a','b']); W['g']=W.a.map(G); W['s']=[frozenset(p) in SIS for p in P]; e=c.a.map(G).map(W.groupby('g').s.mean()).dropna(); print('sisters among same-genus pairs in one forest %d of %d (%.0f%%); among pairs of the same genera that share range %.0f%% (%d pairs); expected with the same genera %.1f pairs'%(c.sister.sum(),len(c),100*c.sister.mean(),100*W.s.mean(),len(W),e.sum()))
s=s[s.a_accepted.map(lambda x:isinstance(x,str))&s.b_accepted.map(lambda x:isinstance(x,str))]; d=sorted(set(c.a)|set(c.b)|set(s.a_accepted)|set(s.b_accepted)); K=pd.DataFrame(cm.cov_of(np.array([back.get(k,k) for k in d])),d,d); h=lambda a,b:1-K.loc[a,b]/np.sqrt(K.loc[a,a]*K.loc[b,b]); x=np.array([h(a,b) for a,b in zip(s.a_accepted,s.b_accepted)]); m=np.isfinite(s.age_ma)&(x>0); sl=np.median(s.age_ma[m]/x[m]); c=c.assign(age=[sl*h(a,b) for a,b in zip(c.a,c.b)]); print('approximate age of split, same-genus pairs in one forest: median %.1f Ma (sisters, median %.1f Ma); scale %.0f Ma'%(c.age.median(),s.age_ma.median(),sl))
print('\n## 3 pairs that part on none of the axes'); AX=['floor','mass','finger','food']; O=N[~N.same]; cut={a:O[a].median() for a in AX}
for ax in(['floor','mass'],['floor','mass','finger'],['floor','mass','food'],AX):
    f=lambda D:(lambda q:(len(q),100*np.mean([all(r[a]<=cut[a] for a in ax) for _,r in q.iterrows()])))(D.dropna(subset=ax)); a,b=f(N[N.same]),f(O); print('%-28s same genus %.0f%% of %d; other genus %.0f%% of %d'%(' + '.join(ax),a[1],a[0],b[1],b[0]))
q=N[N.same].dropna(subset=['floor','mass']); q=q[(q.floor<=.1)&(q.mass<=.25)].sort_values('forests',ascending=False); print('\nalike on floor (<10 points) and mass (<25%):'); print(q[['a','b','forests','floor','mass','food','finger','pitch','sister']].round(2).to_string(index=False))
