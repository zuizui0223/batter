"""python3 retree.py > results/retree.txt : tree tests reported earlier today, repeated with the 1,097-species tree"""
import os,sys,io,contextlib; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from tree_tools import NM,CC,G,np,pd; sys.path.insert(0,os.path.join(HERE,'../voice_open_v1'))
with contextlib.redirect_stdout(io.StringIO()): from lib import cm,back
inv={v:k for k,v in back.items()}
FAM=pd.read_csv(os.path.join(HERE,'../../database/tables/species.csv.gz'),low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family.to_dict()
def cov(S):
    S=[inv.get(s,s) for s in S]; n=len(S); ix=[]; miss=[]
    for a,s in enumerate(S):
        if s in NM: ix.append(NM.get_loc(s))
        else: g={'perimyotis':'pipistrellus'}.get(G(s),G(s)); c=[k for k in NM if G(k)==g]; c=c or [k for k in NM if FAM.get(k)==FAM.get(s)]; assert c,s; ix.append(NM.get_loc(sorted(c)[0])); miss.append(a)
    K=CC[np.ix_(ix,ix)].copy()
    for a in miss:
        m=(np.array(ix)==ix[a]); m[a]=False; K[a,m]=K[m,a]=.97
    np.fill_diagonal(K,1); w,V=np.linalg.eigh(K); return V@np.diag(np.clip(w,1e-6,None))@V.T
cm.cov_of=cov
def go(folder,stop,lab,extra=''):
    d=os.path.join(HERE,'..',folder); os.chdir(d); src=open('run.py').read(); src=src[:src.index(stop)] if stop else src; ns={'__file__':os.path.join(d,'run.py')}; b=io.StringIO(); w=pd.DataFrame.to_csv; pd.DataFrame.to_csv=lambda *a,**k:None
    try:
        with contextlib.redirect_stdout(b): exec(src+'\n'+extra,ns)
    finally: pd.DataFrame.to_csv=w
    print('\n####',lab); print('\n'.join(l for l in b.getvalue().split('\n') if ' P ' in l or 'tree' in l or 'MAIN' in l or 'Holm' in l))
go('hand_dose_v1',None,'hand_dose_v1'); go('across_or_up_v1',"print('\\n## one trait at a time')",'across_or_up_v1'); go('two_steps_world_v1','m1.to_csv(','two_steps_world_v1, same feeding same body')
