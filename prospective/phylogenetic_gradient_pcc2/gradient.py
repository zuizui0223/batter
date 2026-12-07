"""PCC2: independently reimplement frozen full-roster REML and forest holdouts."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from scipy.special import expit
from numpy.polynomial.hermite import hermgauss
from threadpoolctl import threadpool_limits

ROOT=Path(__file__).resolve().parents[2]
P=ROOT/'prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer'
H=ROOT/'prospective/voice_vegetation_validation/capture_reproduction/inputs/vegetation_sites.csv'
SRC={P/'field_inventory.csv':'e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d',P/'node_ages.npz':'f94a6f2547711512d8191e69861d331936bfc12a',H:'d902450a2400135b86a0cfcc205a988a2d09b7b5',P/'sdm_forest_inputs.csv':'b896c98dd12d178db2e20c13fd8c50f629b41c43'}
MODELS={'A':[0,1,2,3,4],'B':[0,1,2,3,4,5],'C':[0,1,2,3,4,6],'D':[0,1,2,3,4,5,6]}
EXT={'Pinkaiti','Rio_Itaya','Madre_Selva','Mocoa','Caparu'}
GH,W=hermgauss(30);W=W/np.sqrt(np.pi)

def read():
    for p,h in SRC.items():
        b=p.read_bytes()
        assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes(1)+b).hexdigest()==h,p
    d=pd.read_csv(P/'field_inventory.csv')
    assert (len(d),d.species.nunique())==(594,194)
    assert not d.duplicated(['forest','condition','method','species']).any()
    with np.load(P/'node_ages.npz',allow_pickle=False) as f:
        names=f['names'].tolist();ages=f['ages_ma'].astype(float)
    assert ages.shape==(20,len(names),len(names))
    assert np.allclose(ages,ages.transpose(0,2,1)) and np.allclose(ages.diagonal(axis1=1,axis2=2),0)
    K=(1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0)
    assert np.linalg.eigvalsh(K).min()>0
    d['tip']=d.species.map(dict(zip(names,range(len(names)))))
    e=pd.read_csv(H).merge(pd.read_csv(P/'sdm_forest_inputs.csv'),on='forest',suffixes=('','_c'),validate='one_to_one')
    assert np.max(np.abs(e.lat-e.lat_c))<1e-6 and np.max(np.abs(e.lon-e.lon_c))<1e-6
    return d,e,K

def panel(raw,e,minimum=5,cap=30,axis='profile'):
    env=e[e.containing_complete & e[axis].notna()].copy()
    if axis=='neighborhood': env=env[env.complete_in_3x3>=3]
    env=env[['forest',axis,'canopy']].rename(columns={axis:'profile'})
    d=raw[(raw.method=='capture')&(raw.records>=minimum)&raw.tip.notna()&raw.forest.ne('PedrasGrandes')].dropna(subset=['low','high','effort_ratio'])
    d=d[d.effort_ratio>0].merge(env,on='forest',validate='many_to_one')
    d=d[d.groupby(['forest','condition']).forest.transform('size')>=2].reset_index(drop=True)
    assert np.allclose(d.low+d.high,d.records)
    d['tip']=d.tip.astype(int)
    n=np.minimum(cap,d.records);h=n*d.high/d.records+.5;l=n*d.low/d.records+.5
    d['y']=np.log(h/l/d.effort_ratio);d['v']=1/h+1/l
    return d

def fit(train,test,K,active):
    u=train.drop_duplicates('forest')
    cols=['profile','canopy'];m=u[cols].mean().to_numpy();s=u[cols].std(ddof=0).to_numpy()
    assert np.all(s>1e-12)
    z=(train[cols].to_numpy()-m)/s
    X=np.column_stack([np.ones(len(train)),z]);assert np.linalg.matrix_rank(X)==3
    zi=(test[cols].to_numpy()-m)/s
    X2=np.column_stack([np.ones(len(test)),zi])
    tips=train.tip.to_numpy();ti=test.tip.to_numpy()
    f=train.forest.to_numpy();fi=test.forest.to_numpy()
    y=train.y.to_numpy();v=train.v.to_numpy();n=len(y)
    def kernels(t1,t2,f1,f2,z1,z2):
        P=K[np.ix_(t1,t2)];S=(t1[:,None]==t2).astype(float);F=(f1[:,None]==f2).astype(float);Z=np.outer(z1,z2)
        return np.stack([P,S,F,S*F,P*F,S*Z,P*Z])[active]
    mats=kernels(tips,tips,f,f,z[:,0],z[:,0]);eye=np.eye(n)
    def obj(t,detail=False):
        C=np.einsum('i,ijk->jk',t,mats);C[np.diag_indices(n)]+=v
        L=cho_factor(C,lower=True,check_finite=False);U=cho_solve(L,X,check_finite=False);cy=cho_solve(L,y,check_finite=False)
        A=X.T@U;LA=cho_factor(A,lower=True,check_finite=False);Ai=cho_solve(LA,np.eye(3),check_finite=False);beta=Ai@(X.T@cy);al=cy-U@beta
        val=.5*(2*np.log(np.diag(L[0])).sum()+2*np.log(np.diag(LA[0])).sum()+y@al)
        if detail:return val,L,U,Ai,beta,al
        inv=cho_solve(L,eye,check_finite=False)
        grad=.5*np.einsum('ij,kij->k',inv-U@Ai@U.T-np.outer(al,al),mats)
        return val,grad
    starts=[[1 if k==0 else .3 for k in active],[.2 if k==0 else .7 for k in active]]
    runs=[minimize(obj,a,jac=True,bounds=[(0,None)]*len(active),method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-7,'maxiter':2000}) for a in starts]
    kkt=[float(np.max(np.abs(np.where(r.x<1e-8,np.minimum(r.jac,0),r.jac)))) for r in runs]
    gap=abs(runs[0].fun-runs[1].fun)
    if gap>1e-5 or max(kkt)>1e-4:raise RuntimeError((active,gap,kkt,[str(r.message) for r in runs]))
    r=min(runs,key=lambda r:r.fun);val,L,U,Ai,beta,al=obj(r.x,True)
    out={'t':r.x.tolist(),'active':active,'val':float(val),'beta':beta.tolist(),'gap':float(gap),'kkt':max(kkt),'stats':{'mean':m.tolist(),'sd':s.tolist()},'pred':[]}
    if len(test):
        cross=np.einsum('i,ijk->jk',r.x,kernels(ti,tips,fi,f,zi[:,0],z[:,0]))
        prior=sum(t*np.diag(k) for t,k in zip(r.x,kernels(ti,ti,fi,fi,zi[:,0],zi[:,0])))
        mu=X2@beta+cross@al
        E=X2-cross@U;pv=prior-(cross*cho_solve(L,cross.T,check_finite=False).T).sum(1)+np.einsum('ij,jk,ik->i',E,Ai,E)
        assert pv.min()>-1e-8
        p=expit(mu[:,None]+np.log(test.effort_ratio.to_numpy())[:,None]+np.sqrt(2*np.maximum(pv,0))[:,None]*GH)@W
        p=np.clip(p,1e-12,1-1e-12);y2=test.high.to_numpy()/test.records.to_numpy()
        q=test[['forest','condition','species']].copy();q['known']=test.species.isin(train.species);q['within']=((test[cols]>=u[cols].min())&(test[cols]<=u[cols].max())).all(axis=1)
        q['y']=y2;q['p']=p;q['ce']=-y2*np.log(p)-(1-y2)*np.log1p(-p);q['mae']=np.abs(y2-p);q['latent_mean']=mu;q['latent_variance']=pv
        out['pred']=q.to_dict('records')
    return out

def summarize(folds):
    rr=[]
    for key,res in folds.items():
        for model,r in res.items():
            for p in r['pred']:rr.append(dict(fold=key,model=model,**p))
    d=pd.DataFrame(rr);res={}
    for name,g in [('all',d),('within',d[d.within]),('known',d[d.known]),('novel',d[~d.known])]:
        if not len(g):continue
        assert not g.duplicated(['forest','condition','species','model']).any()
        site=g.groupby(['forest','species','model'])[['ce','mae']].mean().groupby(['forest','model']).mean().unstack('model')
        record={'forests':len(site),'taxa':g.species.nunique(),'rows':len(g)//4,'means':{k:{m:float(site[k][m].mean()) for m in MODELS} for k in ['ce','mae']},'contrasts':{},'by_forest':[]}
        for a,b in [('A','C'),('B','D'),('A','B'),('C','D')]:
            record['contrasts'][a+'_'+b]={k:{'gain':float((site[k][a]-site[k][b]).mean()),'wins':int((site[k][a]-site[k][b]>1e-10).sum())} for k in ['ce','mae']}
        for f,r in site.iterrows():record['by_forest'].append({'forest':f,**{k:{m:float(r[(k,m)]) for m in MODELS} for k in ['ce','mae']}})
        res[name]=record
    return res

def main():
    raw,e,K=read();d=panel(raw,e);assert (len(d),d.species.nunique(),d.forest.nunique())==(194,72,11)
    full={m:fit(d,d.iloc[0:0],K,a) for m,a in MODELS.items()}
    print('FULL',json.dumps(full),flush=True)
    # Readback of JS full fits on same fixed model.
    here=Path(__file__).resolve().parent
    js=json.loads((here/'FULL_AB.json').read_text());js['C']=json.loads((here/'FULL_C.json').read_text())
    for m,r in js.items():
        assert abs(full[m]['val']-r['val'])<1e-5,(m,full[m]['val'],r['val'])
        assert np.max(np.abs(np.array(full[m]['t'])-r['t']))<1e-3,m
    folds={}
    for forest in sorted(d.forest.unique()):
        train=d[d.forest!=forest];test=d[d.forest==forest]
        folds[forest]={m:fit(train,test,K,a) for m,a in MODELS.items()}
        print('FOLD',forest,{m:round(r['val'],6) for m,r in folds[forest].items()},flush=True)
    block={'five':{m:fit(d[~d.forest.isin(EXT)],d[d.forest.isin(EXT)],K,a) for m,a in MODELS.items()}}
    summary={'one':summarize(folds),'five':summarize(block)}
    sensitivity={}
    for tag,minimum,cap,axis in [('min10',10,30,'profile'),('alternative',5,30,'alternative'),('neighborhood',5,30,'neighborhood'),('cap100',5,100,'profile'),('uncapped',5,np.inf,'profile')]:
        h=panel(raw,e,minimum,cap,axis)
        sensitivity[tag]={'rows':len(h),'taxa':h.species.nunique(),'forests':h.forest.nunique(),'models':{m:fit(h,h.iloc[0:0],K,a) for m,a in MODELS.items()}}
    output={'full':full,'folds':folds,'block':block,'summary':summary,'sensitivity':sensitivity}
    (here/'PCC2_RESULT.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    (here/'PCC2_SUMMARY.json').write_text(json.dumps({'full':full,'summary':summary,'sensitivity':sensitivity},indent=2,allow_nan=False)+'\n')
    for name,r in summary.items():
        print('SUMMARY',name,json.dumps({k:v for k,v in r['all'].items() if k!='by_forest'}),flush=True)
        print('BY_FOREST',name,json.dumps(r['all']['by_forest']),flush=True)
    print('SENSITIVITY',json.dumps({k:{'rows':r['rows'],'taxa':r['taxa'],'forests':r['forests'],'models':{m:{'val':v['val'],'t':v['t'],'kkt':v['kkt']} for m,v in r['models'].items()}} for k,r in sensitivity.items()}),flush=True)
    print('COMPLETE',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1): main()
