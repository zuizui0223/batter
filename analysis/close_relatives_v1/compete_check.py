"""python3 compete_check.py > results/compete_check.txt : leave-one-survey and leave-one-genus checks of compete.py"""
import os,io,contextlib,re; os.chdir(os.path.dirname(os.path.abspath(__file__))); import numpy as np,pandas as pd
src=open('compete.py').read(); ns={'__file__':os.path.abspath('compete.py')}; head=src[:src.index('def curve')]; t=src[src.index('def test'):src.index("print('surveys")]; 
exec(head,ns); exec(t,ns); ns['NB']=1999; R=pd.read_csv('results/compete_pairs.csv'); test=ns['test']; G=ns['G']
C=R[~R.data.str.contains('acoustic|England|Limousin|Cevennes|Kilim|SAFE|Cansiglio')]; f=lambda D,l:print('%-44s numbers %+.3f P %.4f (same genus %+.3f, n %d) | presence %+.3f P %.4f'%(l,*test(D,'r')[:2],D[D.same].r.mean(),D[D.same].r.notna().sum(),*test(D,'z')[:2]))
print('captures'); f(C,'all'); 
for d in C[C.same].data.unique(): f(C[C.data!=d],'without '+d)
f(C[~C.data.str.contains('BioTIME')],'without every BioTIME survey')
for g in('carollia','artibeus','dermanura','sturnira'): f(C[(C.a.map(G)!=g)&(C.b.map(G)!=g)],'without '+g)
q=C[C.same].groupby(['a','b']).r.mean(); print('distinct same-genus pairs in captures %d, positive %d'%(len(q),(q>0).sum())); q=C[C.same].assign(g=C.a.map(G)).groupby('g').r.agg(['mean','size']); print(q.round(2).to_string())
