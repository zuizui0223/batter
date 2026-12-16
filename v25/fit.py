from pathlib import Path
from itertools import combinations
from collections import defaultdict
import numpy as np,pandas as pd,zipfile,base64,io
from scipy.special import expit
from scipy.optimize import minimize
out=Path(__file__).resolve().parent
root=out.parent
f=root/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
a=pd.read_csv(zipfile.ZipFile(io.BytesIO(base64.b64decode(f.read_bytes()))).open('pair_decisions_v09.csv'))
morph=['log_LD3_FL','log_LD5_FL','log_FL','log_AR','log_PF']
diet=list(a.filter(regex='^det_'))
features=morph+diet
t=a.query('joint_JDF==1 and digit_unflagged==1 and diet_complete==1')[['taxon_key','vouchers']+features].drop_duplicates().set_index('taxon_key').sort_index()
assert t.index.is_unique and not t.isna().any().any() and (t[diet].sum(axis=1)==100).all()
names=t.index.to_numpy()
genera=np.array([s.split('_')[0] for s in names])
M=t[morph].to_numpy()
F=t[diet].to_numpy()/100.
models=['0','D','W','A','F','DWAF','WAF','DAF','DWF','DWA']
def logit(X,y,w,intercept,penalty=1):
    penalty=np.full(X.shape[1],float(penalty))
    if intercept:penalty[0]=0
    b=np.zeros(X.shape[1])
    def loss(z):return w@(np.logaddexp(0,X@z)-y*(X@z))+0.5*penalty@(z*z)
    for _ in range(60):
        p=expit(X@b);grad=X.T@(w*(p-y))+penalty*b
        if np.max(np.abs(grad))<1e-8:break
        step=np.linalg.solve((X.T*(w*p*(1-p)))@X+np.diag(penalty),grad)
        while loss(b-step)>loss(b)+1e-12:step/=2
        b-=step
    assert np.max(abs(grad))<1e-6
    return b
def build(case):
    d=pd.read_csv(root/'v23'/('records_'+('n10' if case=='n10' else 'main')+'.csv'))
    if case=='noMadre':d=d[d.landscape_id!='Madre_Selva']
    if case=='vouchers2':d=d[d.taxon_key.isin(t.index[t.vouchers>=2])]
    d=d[d.taxon_key.isin(names)].copy()
    d['code']=t.index.get_indexer(d.taxon_key)
    x=d.pivot(index='landscape_id',columns='code',values='y')
    direction=[];stable=[]
    for i,j in combinations(x,2):
        r=(x[i]-x[j]).dropna()
        valid=r[abs(r)>1e-10]
        for site,gap in valid.items():
            direction.append((i,j,site,'',int(gap>0),len(r)>=3))
        for (s,u),(h,v) in combinations(valid.items(),2):
            stable.append((i,j,s,h,int(u*v>0),len(valid)>=3))
    return direction,stable
def compute(case,task,rows):
    stable=task=='agreement'
    I,J,S,H,Y,eligible=[np.array(g) for g in zip(*rows)]
    P=I*len(t)+J
    groups=defaultdict(list)
    for l in np.flatnonzero(eligible):groups[S[l],H[l],*sorted({genera[I[l]],genera[J[l]]})].append(l)
    rec=[]
    for (s,h,*g),test in groups.items():
        keep=~np.isin(genera[I],g)&~np.isin(genera[J],g)&(S!=s)
        if stable:keep&=(S!=h)&(H!=s)&(H!=h)
        train=np.flatnonzero(keep)
        taxa=np.union1d(I[keep],J[keep])
        forests=set(S[keep])|set(H[keep]);forests.discard('')
        assert not set(genera[taxa]).intersection(g) and not forests.intersection([s,h])
        data=[dict(case=case,task=task,a=names[I[l]],b=names[J[l]],forest=S[l],second=H[l],observed=Y[l],train_taxa=len(taxa),train_pairs=len(set(P[keep])),train_forests=len(forests)) for l in test]
        if len(taxa)<2 or (stable and len(set(Y[keep]))<2):
            rec.extend(data);continue
        _,grp,count=np.unique((P if stable else S)[keep],return_inverse=True,return_counts=True)
        w=1/count[grp]
        sd=M[taxa].std(axis=0,ddof=1)
        assert np.all(sd>0)
        A=(M[I]-M[J])/sd
        D,W,B=A[:,:2],A[:,2:4],A[:,4:]
        if stable:
            X={k:np.sqrt((v**2).mean(axis=1,keepdims=True)) for k,v in zip('DWA',[D,W,B])}
            X['F']=abs(F[I]-F[J]).sum(axis=1,keepdims=True)/2
        else:X=dict(D=D,W=W,A=B,F=np.sqrt(F[I])-np.sqrt(F[J]))
        for name in models:
            if name=='0':pr=np.full(len(test),np.average(Y[keep],weights=w) if stable else .5)
            else:
                X0=np.column_stack([X[k] for k in name])
                if stable:X0=np.column_stack([np.ones(len(Y)),X0])
                beta=logit(X0[keep],Y[keep],w,stable)
                pr=expit(X0[test]@beta)
            for o,v in zip(data,pr):o[name]=v
        rec.extend(data)
    return pd.DataFrame(rec)
def evaluate(q):
    d=q.dropna(subset=models).copy()
    if len(d)==0:return []
    d['pair']=d.a+'|'+d.b
    group='pair' if d.task.iloc[0]=='agreement' else 'forest'
    def avg(a,k):return pd.Series(a,index=d.index).groupby(d[k]).mean().mean()
    y=d.observed.to_numpy()
    vals=[]
    for name in models:
        p=np.clip(d[name].to_numpy(),1e-10,1-1e-10)
        hit=(1+np.sign(np.round(p-.5,10))*np.sign(y-.5))/2
        log=y*np.log(p)+(1-y)*np.log1p(-p)
        vals.append([d.case.iloc[0],d.task.iloc[0],name,len(q),len(d),d.pair.nunique(),len(set(d.forest)|set(d.second)-{''}),d.train_pairs.min(),d.train_taxa.min(),avg(log,group),avg(hit,group),avg(log,'pair'),avg(hit,'pair'),avg(y,group)])
    return vals
if __name__=='__main__':
    rows=[];pred=[]
    for case in ['main','noMadre','vouchers2','n10']:
        for task,x in zip(['direction','agreement'],build(case)):
            v=compute(case,task,x);pred.append(v);rows+=evaluate(v)
    r=pd.DataFrame(rows,columns='case task model eligible tested pairs forests min_train_pairs min_train_taxa logscore accuracy pair_logscore pair_accuracy event_rate'.split())
    r.to_csv(out/'scores.csv',index=False)
    pd.concat(pred).to_csv(out/'predictions.csv',index=False)
    print(r.query('case=="main"').round(4).to_string(index=False))
    print(r.query("case!='main' and model=='DWAF'").round(4).to_string(index=False))
