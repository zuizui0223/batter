"""JDF29-D: exact conditional spatial decomposition; no refitting."""
from pathlib import Path
from itertools import permutations
from zipfile import ZipFile
import hashlib, json, sys
import numpy as np
import pandas as pd
from scipy.spatial import Delaunay
from scipy.special import expit, logit
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).resolve().parent
archive=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def gitsha(p):
    b=Path(p).read_bytes()
    return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(archive)=='78896221559adf436113d6ccf9484eaf1e19e4b9c44ffb6b0b46b2ae052b92e4'
assert gitsha(here/'JDF29_RESULT_20261205.json')=='b55265000636c27c0385b86e3c3805ff57fc660c'
assert gitsha(here/'JDF29_MAP_RESULT_20261205.json')=='41c8e8c5e89fb460b592bed7b88e46fc5fa62ddf'
res=json.loads((here/'JDF29_RESULT_20261205.json').read_text())
inp=json.loads((here/'JDF29_INPUT_20261205.json').read_text())
assert gitsha(here/'JDF29_INPUT_20261205.json')==res['input_blob']
with ZipFile(archive) as z:
    assert z.testzip() is None
    members={Path(x).name:x for x in z.namelist() if not x.endswith('/')}
    assert len(members)==sum(not x.endswith('/') for x in z.namelist())
    cells=pd.read_csv(z.open(members['cells.csv.gz']),compression='gzip')
    saved={w:dict(np.load(z.open(members[f'allocations_{w}.npz']))) for w in [.25,.5,.75]}
    receipt=json.loads(z.read(members['result.json']))
assert not cells.duplicated(['row','col']).any()
assert len(cells)==receipt['n_cells']==17007
names=res['full']['species'];assert len(names)==29
u=saved[.5]['horizontal'].astype(float)
assert u.shape==(17007,29) and np.isfinite(u).all() and (u>=0).all()
assert np.max(abs(u.sum(1)-1))<1e-12
for w,a in saved.items():
    assert a['names'].tolist()==names
    assert np.array_equal(a['row'],cells.row) and np.array_equal(a['col'],cells.col)
    assert np.array_equal(a['horizontal'],u)
assert (u>0).any(0).sum()==28
f=res['full'];L=np.array(f['L']);scale=np.array([f['scaled'][s] for s in names])
hs,ps=f['cs'],f['ps']
h=cells.canopy.to_numpy();p=cells.profile.to_numpy();N=len(cells)
keys=pd.MultiIndex.from_frame(cells[['parent_row','parent_col']])
parents,inv,cnt=np.unique(np.array(list(keys)),axis=0,return_inverse=True,return_counts=True)
M=len(parents);assert M==481
first=np.array([np.flatnonzero(inv==i)[0] for i in range(M)])
assert np.max(abs(u-u[first][inv]))<1e-12
assert np.max(abs(h-h[first][inv]))<1e-10
u0=u[first].mean(0);assert abs(u0.sum()-1)<1e-12
donor=np.array([[r['canopy'],r['profile']] for r in inp['sites']])
hull=Delaunay(donor)
def inside(h,p):
    h,p=np.broadcast_arrays(h,p)
    return hull.find_simplex(np.column_stack([h.ravel(),p.ravel()]),tol=1e-10)>=0
assert inside(h,p).all() and inside(hs[0],ps[0]).all()
cross=inside(h,np.full(N,ps[0]))&inside(np.full(N,hs[0]),p)
assert cross.any()
sub=np.flatnonzero(cross);all_idx=np.arange(N)
domain={'skeletal':scale[:,3:5],'acoustic':scale[:,1:2]}
models=['D','A','J']
# Use the exact saved linear design; coefficients never changed.
def design(H,P,m):
    H=(H-hs[0])/hs[1];P=(P-ps[0])/ps[1]
    fl,pf,ar,d3,d5=scale.T
    x=np.column_stack([L,fl,pf,pf*H])
    if m=='A':x=np.column_stack([x,ar,ar*H])
    if m in ('D','J'):x=np.column_stack([x,d3,d5,d3*H,d5*H])
    if m in ('A','J'):x=np.column_stack([x,pf*P])
    return x
eta={}
for m in models:
    b=np.array(f['coef'][m])
    a=design(hs[0],ps[0],m)@b
    dh=design(hs[0]+hs[1],ps[0],m)@b-a
    dp=design(hs[0],ps[0]+ps[1],m)@b-a
    eta[m]=(a,dh,dp)
    if m=='D':assert np.max(abs(dp))<1e-12
    else:assert b[-1]<0 and np.max(abs(dp-b[-1]*scale[:,1]))<1e-12
def logits(H,P,m):
    a,dh,dp=eta[m]
    return a[None,:]+((np.atleast_1d(H)-hs[0])/hs[1])[:,None]*dh+((np.atleast_1d(P)-ps[0])/ps[1])[:,None]*dp
audit={'q_replay_max':0.,'fd_replay_max_pp':0.,'closure_max':0.,'shapley_closure_pp':0.,'covariance_closure':0.,'variance_identity':0.,'derivative_max_error':0.,'max_calibration_iterations':0,'fd_identity_pp':0.,'local_monotonic_violations':0}
def calibrate(U,e,w):
    U,e=np.broadcast_arrays(U,e)
    l=logit(w)-e.max(1);r=logit(w)-e.min(1)
    x=logit(w)-(U*e).sum(1)
    for k in range(80):
        q=expit(e+x[:,None]);err=(U*q).sum(1)-w
        if np.max(abs(err))<2e-14:break
        l=np.where(err<0,x,l);r=np.where(err>0,x,r)
        d=(U*q*(1-q)).sum(1)
        z=x-err/np.maximum(d,1e-16)
        active=abs(err)>=2e-14
        z=np.where((z>l)&(z<r),z,(l+r)/2)
        x=np.where(active,z,x)
    else:raise RuntimeError('allocation calibration')
    audit['max_calibration_iterations']=max(audit['max_calibration_iterations'],k+1)
    audit['closure_max']=max(audit['closure_max'],float(np.max(abs(err))))
    return q
def metrics(U,e,w):
    U,e=np.broadcast_arrays(U,e);q=calibrate(U,e,w)
    up=U*q/w;down=U*(1-q)/(1-w)
    B={}
    for d,X in domain.items():
        mu=U@X;G=2*((U@(X*X)).sum(1)-(mu*mu).sum(1))/X.shape[1]
        assert (G>1e-12).all()
        diff=up@X-down@X
        beta=2*w*(1-w)*(diff*diff).sum(1)/X.shape[1]
        B[d]=100*beta/G
        if d=='acoustic':
            B['signed_pf']=diff[:,0]
            B['gamma_pf']=G
    return B,q
def cov(a,b,v):
    v=v/v.sum();return float(np.sum(v*(a-np.dot(v,a))*(b-np.dot(v,b))))
def rho(a,b):
    if np.ptp(a)<1e-12 or np.ptp(b)<1e-12:return None
    return float(spearmanr(a,b).statistic)
def pear(a,b,v):
    var=cov(a,a,v)*cov(b,b,v)
    return cov(a,b,v)/np.sqrt(var) if var>1e-24 else None
def qtl(x):return [float(v) for v in np.quantile(x,[0,.1,.5,.9,1])]
def groupmean(a,g,n):
    return np.bincount(g,weights=a,minlength=n)/np.maximum(np.bincount(g,minlength=n),1)
def describe(S,A,ix):
    g=inv[ix];c=np.bincount(g,minlength=M);occupied=c>0
    v=1/c[g]
    return {'native_rho':rho(S,A),'native_pearson':pear(S,A,np.ones(len(S))),
            'parent_equal_pearson':pear(S,A,v),
            'parent_mean_rho':rho(groupmean(S,g,M)[occupied],groupmean(A,g,M)[occupied]),
            'parent_mean_pearson':pear(groupmean(S,g,M)[occupied],groupmean(A,g,M)[occupied],np.ones(occupied.sum())),
            'skeletal_quantile':qtl(S),'acoustic_quantile':qtl(A)}
def attribute(phis,target,ix):
    result={};g=inv[ix];c=np.bincount(g,minlength=M)
    for k,v in [('native',np.ones(len(ix))),('parent_equal',1/c[g])]:
        var=cov(target,target,v)
        assert var>1e-20
        terms={n:cov(z,target,v)/var for n,z in phis.items()}
        audit['covariance_closure']=max(audit['covariance_closure'],abs(sum(terms.values())-1))
        result[k]={'variance':var,'sd':np.sqrt(var),'shares':terms,
                   'component_sd':{n:np.sqrt(max(0,cov(z,z,v))) for n,z in phis.items()}}
    return result
def cross_cov(P,S,targetP,targetS,ix):
    g=inv[ix];c=np.bincount(g,minlength=M)
    v=1/c[g];obs=cov(targetP,targetS,v)
    mat={a:{b:cov(x,y,v) for b,y in S.items()} for a,x in P.items()}
    total=sum(sum(r.values()) for r in mat.values())
    audit['covariance_closure']=max(audit['covariance_closure'],abs(obs-total))
    return {'parent_equal_covariance':obs,'matrix':mat}
def within(x,y):
    X=groupmean(x,inv,M)[inv];Y=groupmean(y,inv,M)[inv]
    ans={}
    for k,v in [('native',np.ones(N)),('parent_equal',1/cnt[inv])]:
        a=cov(x,x,v);b=cov(y,y,v);ax=cov(X,X,v);by=cov(Y,Y,v)
        wx=cov(x-X,x-X,v);wy=cov(y-Y,y-Y,v);cc=cov(x,y,v);bc=cov(X,Y,v);wc=cov(x-X,y-Y,v)
        audit['variance_identity']=max(audit['variance_identity'],abs(a-ax-wx),abs(b-by-wy),abs(cc-bc-wc))
        ans[k]={'skeletal_within_share':wx/a,'acoustic_within_share':wy/b,
                'total_cov':cc,'between_cov':bc,'within_cov':wc,
                'within_pearson':wc/np.sqrt(wx*wy) if wx*wy>1e-24 else None,
                'between_pearson':bc/np.sqrt(ax*by) if ax*by>1e-24 else None}
    return ans
def sign(x):return np.where(x>1e-10,1,np.where(x< -1e-10,-1,0))
local=[]
for i in range(M):
    ix=np.flatnonzero(inv==i)
    if len(ix)<10:continue
    a,b=np.quantile(p[ix],[.1,.9])
    if b-a<=1e-12:continue
    local.append((i,a,b))
local=np.array(local);ids=local[:,0].astype(int);pl,ph=local[:,1],local[:,2];lh=h[first][ids];lu=u[first][ids]
assert inside(lh,pl).all() and inside(lh,ph).all()
summary={'status':'scenario_only','gate':res['gate'],'source_zip_sha256':sha(archive),'n_cells':N,'n_parents':M,'n_factorial_cells':len(sub),'n_factorial_parents':len(np.unique(inv[sub])),'n_local_parents':len(ids),'reference':{'composition_parent_mean':dict(zip(names,u0.tolist())),'canopy':hs[0],'profile':ps[0]},'local_profile_delta_quantile':qtl(ph-pl),'models':{}}
outframes=[];localframes=[]
for w in [.25,.5,.75]:
    for m in models:
        print('START',w,m,flush=True)
        # All-reference, C only, E only, and all actual, on complete original support.
        F={}
        for mask in (0,1,6,7,2,3,4,5):
            ix=all_idx if mask in (0,1,6,7) else sub
            U=u[ix] if mask&1 else np.broadcast_to(u0,(len(ix),len(u0)))
            H=h[ix] if mask&2 else np.full(len(ix),hs[0])
            P=p[ix] if mask&4 else np.full(len(ix),ps[0])
            F[mask],q=metrics(U,logits(H,P,m),w)
            if mask==7:
                audit['q_replay_max']=max(audit['q_replay_max'],float(np.max(abs(q-saved[w][m]))))
                for d in domain:
                    old=cells[f'{d}_{m}_{w}_beta_pct'].to_numpy()
                    audit['fd_replay_max_pp']=max(audit['fd_replay_max_pp'],float(np.max(abs(old-F[7][d]))))
        detail={'two_factor':{},'three_factor':{},'cross_domain':{},'within_parent':within(F[7]['skeletal'],F[7]['acoustic'])}
        frame=cells[['row','col','parent_row','parent_col']].copy()
        frame['share']=w;frame['model']=m;frame['factorial_support']=cross
        d2={};d3={}
        for d in domain:
            y={k:v[d] for k,v in F.items()}
            pc=.5*(y[1]-y[0]+y[7]-y[6]);pe=.5*(y[6]-y[0]+y[7]-y[1])
            audit['shapley_closure_pp']=max(audit['shapley_closure_pp'],float(np.max(abs(pc+pe-(y[7]-y[0])))))
            d2[d]={'C':pc,'E':pe}
            detail['two_factor'][d]=attribute(d2[d],y[7],all_idx)
            # Same two-factor on exactly the factorial subset.
            detail['two_factor'][d]['subset']=attribute({'C':pc[sub],'E':pe[sub]},y[7][sub],sub)
            z={k:(v[sub] if k in (0,1,6,7) else v) for k,v in y.items()}
            sh=np.zeros((3,len(sub)))
            for order in permutations(range(3)):
                cur=0
                for bit in order:
                    new=cur|(1<<bit);sh[bit]+=(z[new]-z[cur])/6;cur=new
            audit['shapley_closure_pp']=max(audit['shapley_closure_pp'],float(np.max(abs(sh.sum(0)-(z[7]-z[0])))))
            d3[d]=dict(zip(['C','H','P'],sh))
            detail['three_factor'][d]=attribute(d3[d],z[7],sub)
            for k,v in {'ref':y[0],'C_only':y[1],'E_only':y[6],'actual':y[7],'phi_C':pc,'phi_E':pe}.items():frame[d+'_'+k]=v
            for k,v in d3[d].items():
                frame[d+'_phi3_'+k]=np.nan;frame.loc[sub,d+'_phi3_'+k]=v
        for k,n in [(0,'reference'),(1,'composition_only'),(6,'environment_only'),(7,'actual')]:
            detail['cross_domain'][n]=describe(F[k]['skeletal'],F[k]['acoustic'],all_idx)
        detail['cross_covariance_two']=cross_cov(d2['skeletal'],d2['acoustic'],F[7]['skeletal'],F[7]['acoustic'],all_idx)
        detail['cross_covariance_three']=cross_cov(d3['skeletal'],d3['acoustic'],F[7]['skeletal'][sub],F[7]['acoustic'][sub],sub)
        frame['signed_pf']=F[7]['signed_pf'];outframes.append(frame)
        # Local profile-only contrast; exact fixed parent composition and canopy.
        B0,q0=metrics(lu,logits(lh,pl,m),w);B1,q1=metrics(lu,logits(lh,ph,m),w)
        diff={k:B1[k]-B0[k] for k in ('skeletal','acoustic','signed_pf')}
        pf=scale[:,1];mid=(pl+ph)/2
        _,qm=metrics(lu,logits(lh,mid,m),w)
        vv=lu*qm*(1-qm);pv=(vv@pf)/vv.sum(1)
        beta=0. if m=='D' else f['coef'][m][-1]
        der=beta*(vv*(pf[None,:]-pv[:,None])**2).sum(1)/(w*(1-w)*ps[1])
        step=np.minimum(1e-5*ps[1],(ph-pl)/4)
        plus,_=metrics(lu,logits(lh,mid+step,m),w);minus,_=metrics(lu,logits(lh,mid-step,m),w)
        fd=(plus['signed_pf']-minus['signed_pf'])/(2*step)
        audit['derivative_max_error']=max(audit['derivative_max_error'],float(np.max(abs(fd-der))))
        # Rao fraction for scalar PF is proportional to squared signed centroid.
        for B in (B0,B1):
            chk=100*2*w*(1-w)*B['signed_pf']**2/B['gamma_pf']
            audit['fd_identity_pp']=max(audit['fd_identity_pp'],float(np.max(abs(chk-B['acoustic']))))
        signs={k:{'increase':int((sign(v)==1).sum()),'decrease':int((sign(v)==-1).sum()),'tie':int((sign(v)==0).sum()),'change_quantiles':qtl(v)} for k,v in diff.items()}
        mono=int((diff['signed_pf']>1e-10).sum());audit['local_monotonic_violations']+=mono
        if m=='D':assert all(np.max(abs(v))<1e-10 for v in diff.values())
        else:assert mono==0 and np.max(der)<=1e-10
        detail['local']={'n':len(ids),'signs':signs,'signed_pf_low_quantile':qtl(B0['signed_pf']),'signed_pf_high_quantile':qtl(B1['signed_pf']),
                         'positive_to_negative':int(((sign(B0['signed_pf'])==1)&(sign(B1['signed_pf'])==-1)).sum()),
                         'negative_to_positive':int(((sign(B0['signed_pf'])==-1)&(sign(B1['signed_pf'])==1)).sum()),
                         'both_negative':int(((sign(B0['signed_pf'])==-1)&(sign(B1['signed_pf'])==-1)).sum()),
                         'both_positive':int(((sign(B0['signed_pf'])==1)&(sign(B1['signed_pf'])==1)).sum()),
                         'derivative_quantile_raw_profile':qtl(der)}
        lf=pd.DataFrame({'parent_row':parents[ids,0],'parent_col':parents[ids,1],'share':w,'model':m,'n_native':cnt[ids],'p10':pl,'p90':ph,'canopy':lh,'derivative':der})
        for k in diff:lf[k+'_p10']=B0[k];lf[k+'_p90']=B1[k];lf[k+'_delta']=diff[k]
        localframes.append(lf)
        summary['models'][f'{w}_{m}']=detail
assert audit['q_replay_max']<1e-10 and audit['fd_replay_max_pp']<1e-8
assert audit['shapley_closure_pp']<1e-8 and audit['covariance_closure']<1e-8
assert audit['variance_identity']<1e-8 and audit['derivative_max_error']<1e-6 and audit['fd_identity_pp']<1e-8
summary['audit']=audit
allf=pd.concat(outframes,ignore_index=True);localf=pd.concat(localframes,ignore_index=True)
allf.to_csv(out/'cell_decomposition.csv.gz',index=False);localf.to_csv(out/'parent_profile_contrasts.csv',index=False)
# Save a compact 2x3 geographic diagnostic with explicit scenario labeling.
sel=allf[(allf.share==.5)&(allf.model=='J')].reset_index(drop=True)
assert np.array_equal(sel.row,cells.row) and np.array_equal(sel.col,cells.col)
fig,axs=plt.subplots(2,3,figsize=(12,8),constrained_layout=True)
for r,d in enumerate(domain):
    for c,key in enumerate(('actual','phi_C','phi_E')):
        ax=axs[r,c];v=sel[d+'_'+key]
        if key=='actual':sc=ax.scatter(cells.lon,cells.lat,c=v,s=1.5,cmap='viridis',linewidths=0)
        else:
            lim=max(abs(v.min()),abs(v.max()),1e-6);sc=ax.scatter(cells.lon,cells.lat,c=v,s=1.5,cmap='coolwarm',vmin=-lim,vmax=lim,linewidths=0)
        ax.set_aspect('equal');ax.set_xlabel('Longitude');ax.set_ylabel('Latitude');ax.set_title(d+' / '+key);fig.colorbar(sc,ax=ax,label='pp')
fig.suptitle('JDF29 scenario only: between-layer FD and reference-based decomposition (w=0.5)')
fig.savefig(out/'decomposition.png',dpi=180);plt.close(fig)
(out/'result.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
# Full numerical receipt stays in artifact; compact log supplies core summaries.
brief={k:{'two_factor':{d:v['two_factor'][d]['parent_equal']['shares'] for d in domain},
          'three_factor':{d:v['three_factor'][d]['parent_equal']['shares'] for d in domain},
          'rho':{n:q['native_rho'] for n,q in v['cross_domain'].items()},
          'rho_parent':{n:q['parent_mean_rho'] for n,q in v['cross_domain'].items()},
          'within':v['within_parent']['parent_equal'],'local':v['local']} for k,v in summary['models'].items()}
print('JDF29_DECOMP_RESULT '+json.dumps({k:v for k,v in summary.items() if k not in ('models','reference')},allow_nan=False),flush=True)
print('JDF29_DECOMP_SUMMARIES '+json.dumps(brief,allow_nan=False),flush=True)
