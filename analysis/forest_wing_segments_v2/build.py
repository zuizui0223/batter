import numpy as np,pandas as pd
d=pd.read_csv('community.csv');z=pd.read_csv('traits.csv',index_col=0)
cols='MC3 PP3 PD3 MC5 PP5 PD5'.split()
l=open('husson.txt').read().splitlines()
rec=[x.split() for x in open('prose.txt')]
assert len(l)%9==0
for j in range(0,len(l),9):
 page,key,cc=l[j].split();cc=cc.split(',')
 for i,t in enumerate(zip(*[v.split() if v!='-' else ['0']*len(cc) for v in l[j+1:j+9]],strict=True)):
  rec.append([page,key,cc[i],*t])
 assert i+1==len(cc)
a=pd.DataFrame(rec,columns='pdf_page key column FA MC3 PP3 P2_3 P3_3 MC5 PP5 PD5'.split())
a=a.astype({k:float for k in a.columns[3:]})
a['PD3']=a.P2_3+a.P3_3
assert (a[cols]>0).all().all() and not a.duplicated(['pdf_page','column']).any()
a.to_csv('specimens.csv',index=False)
h=np.exp(np.log(a.set_index('key')[cols+['FA']]).groupby(level=0).mean())
h['source']='H';h['n']=a.groupby('key').size()
b=pd.read_csv('lengths.csv',index_col=0);b=b[b.index.isin(d.bat)&(b[cols]>0).all(axis=1)]
c=pd.read_csv('ct.csv',index_col='key')
names='trinycteris_nicefori gardnerycteris_crenulata platyrrhinus_helleri mesophylla_macconnelli nanonycteris_veldkampii perimyotis_subflavus'.split()
c=c.loc[names];assert c.Lifestage.eq('adult').all()
c=c[cols].copy();c['FA']=z.FA;c['source']='CT'
base=b[~b.index.duplicated()]
allb=pd.concat([base,c,h]);allb.to_csv('available.csv')
print(len(a),len(h),len(set(h.index)-set(base.index)),d.bat.nunique(),allb.index.nunique())
q=allb[~allb.index.duplicated()].join(z.drop(columns='FA'))
print(q.loc[q.voice_low.isna()|q.FA.isna(),['source','FA','voice_low']])
audit=d.groupby(['method','bat']).agg(forests=('forest','nunique'),quant=('rank_only',lambda x:(~x).sum())).reset_index().join(q[['source','FA']],on='bat').join(z[['family','voice_low','mass']],on='bat')
audit['tree']=audit.bat.isin(np.load('subset.npz')['keys'])
audit['eligible']=audit[['source','FA','voice_low','mass']].notna().all(axis=1)&audit.tree&(audit['quant']>0)
audit.to_csv('audit.csv',index=False)
print(audit.groupby('method').eligible.sum())
print(audit[audit.eligible].bat.unique())
