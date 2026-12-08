import pathlib,csv,gzip,json,hashlib,collections,math
import numpy as np
ROOT=pathlib.Path('prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript')
B=ROOT/'ecological_niche_atlas/three_axis_sdm'
paths=[B/'parent_H.csv',B/'species_model.csv',B/'parent_metrics.csv',B/'summary.json',ROOT/'all_pair_layer_transfer/pair_rank/vegetation/map_environment.csv.gz',ROOT/'traits.csv']
hashes=['a6ea90ea7cad52eb83c233bbd9b41220f2217b1f','be1dbca89036a6d97804355fe274052a72928824','2f30a2b834d62ff4ae92b66b7622a79f38bcf6fe','e7fccbef9d4437509372a233d0ac8d29c1014668','97d0133b82bccb891dcffe4468f83765b949e7d3','4918c802c8eced5472e6e6bf791ee597abd6973f']
for p,h in zip(paths,hashes):
    b=p.read_bytes();assert hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==h,(str(p),'hash')
def read(p):
    op=gzip.open if p.suffix=='.gz' else open
    with op(p,'rt',newline='') as f:return list(csv.DictReader(f))
H=read(paths[0]);M={x['species']:x for x in read(paths[1])};P={int(x['parent']):x for x in read(paths[2])};S=json.loads(paths[3].read_text());T={x['species']:x for x in read(paths[5])};E=read(paths[4])
assert len(H)==10563 and len(M)==25 and len(P)==491
hs=collections.defaultdict(dict)
for r in H:
    k=int(r['parent']);s=r['species'];assert s not in hs[k] and s in M and 0<float(r['H'])<=1
    hs[k][s]=float(r['H'])
env=S['refEnvironment'];hull=np.asarray(S['hull'])
def inside(c,p):
    z=np.array([c,p]);a=hull;b=np.roll(a,-1,axis=0);d=b-a;e=z-a
    return np.all(d[:,0]*e[:,1]-d[:,1]*e[:,0]>=-1e-8)
cells=collections.defaultdict(list);ids=set()
for r in E:
    c,p=float(r['canopy']),float(r['profile']);pa=int(float(r['parent_row']))*360+int(float(r['parent_col']))
    if not inside(c,p) or len(hs.get(pa,{}))<2:continue
    key=(r['row'],r['col']);assert key not in ids;ids.add(key)
    cells[pa].append((c,p,float(r['lat']),float(r['lon'])))
assert len(cells)==491 and len(ids)==18639 and sum(len(v)*len(hs[k]) for k,v in cells.items())==412987
def sig(x):return 1/(1+np.exp(-x))
def logits(sp,e):
    a=np.array([float(M[s]['alpha']) for s in sp])
    b=np.array([[sum(float(M[s][k+'_'+f]) for k in ('ARreported','PFreported','plant')) for f in ('canopy','profile')] for s in sp])
    z=np.array([[(r[i]-env[f]['mean'])/env[f]['sd'] for i,f in enumerate(('canopy','profile'))] for r in e])
    return a[None,:]+z@b.T
replay=0
for pa,e in cells.items():
    sp=sorted(hs[pa]);h=np.array([hs[pa][s] for s in sp]);h/=h.sum()
    assert len(e)==int(P[pa]['fine_cells']) and len(sp)==int(P[pa]['n'])
    replay=max(replay,abs((sig(logits(sp,e))@h).mean()-float(P[pa]['upper_mass'])))
assert replay<1e-9,replay
def finitepositive(s,k):
    try:v=float(T[s][k]);return np.isfinite(v) and v>0
    except (KeyError,ValueError,TypeError):return False
traits={}
for name,sp,cols in [('joint',sorted(M),['AR','PF','plant_fraction']),('mass',sorted(s for s in M if finitepositive(s,'analysis_mass_g')),['log_mass']),('wingloading',sorted(s for s in M if finitepositive(s,'WL_N_m2')),['log_WL'])]:
    if name=='joint':a=np.array([[float(M[s][k]) for k in cols] for s in sp])
    else:a=np.log(np.array([[float(T[s]['analysis_mass_g' if name=='mass' else 'WL_N_m2'])] for s in sp]))
    a=(a-a.mean(axis=0))/a.std(axis=0);traits[name]=(dict(zip(sp,a)),cols)
print('AUDIT_SOURCE',json.dumps(dict(parents=len(cells),fine_cells=len(ids),incidences=412987,replay=replay,trait_rosters={k:len(v[0]) for k,v in traits.items()})),flush=True)

import itertools
ALL=sorted(M)
Xall=np.array([[float(M[s][k]) for k in ('AR','PF','plant_fraction')] for s in ALL])
Xall=(Xall-Xall.mean(axis=0))/Xall.std(axis=0)
idx={s:i for i,s in enumerate(ALL)}
A=np.array([float(M[s]['alpha']) for s in ALL])
Bcoef=np.array([[[float(M[s][k+'_'+f]) for f in ('canopy','profile')] for k in ('ARreported','PFreported','plant')] for s in ALL])
G=np.array([float(M[s]['plant_fraction'])>=.5 for s in ALL])
errors=collections.defaultdict(float);counts=collections.Counter()
def update(k,v):
    errors[k]=max(errors[k],float(np.max(np.abs(v))));counts[k]+=np.size(v)
def geometry(h,X):
    mu=h@X;d=((X-mu)**2).mean(axis=1);V=h@d
    assert V>1e-12
    return d,V,(h*(d-V)/V)
def score(q,h,X):
    d,V,w=geometry(h,X)
    return q@w
def guild(q,h,X,g):
    d,V,w=geometry(h,X);bar=q@h
    total=q@w;within=np.zeros(len(q));between=within.copy()
    for k in (False,True):
        ix=g==k;m=h[ix].sum()
        if m<=0:continue
        hg=h[ix]/m;dg=hg@d[ix];qg=q[:,ix]@hg
        within+=m*((q[:,ix]*d[ix])@hg-qg*dg)/V
        between+=m*(qg-bar)*(dg-V)/V
    update('guild',total-within-between)
    return within,between
def shap(parts,base,h,X):
    K=parts.shape[1];v={}
    for mask in range(1<<K):
        sel=[j for j in range(K) if mask>>j&1]
        v[mask]=score(sig(base+(parts[:,sel,:].sum(axis=1) if sel else np.zeros_like(parts[:,0,:]))),h,X)
    out=[]
    for j in range(K):
        s=np.zeros(len(parts))
        for mask in range(1<<K):
            if mask>>j&1:continue
            n=mask.bit_count();w=math.factorial(n)*math.factorial(K-n-1)/math.factorial(K)
            s+=w*(v[mask|(1<<j)]-v[mask])
        out.append(s)
    update('shapley',sum(out)-v[(1<<K)-1]+v[0])
    return out
def loss(q,h,X,d,side):
    exposure=q if side=='upper' else 1-q
    w=h[None,:]*(1-np.asarray(d)[...,None]*exposure)
    R=w.sum(axis=1);p=w/R[:,None];mu=p@X
    base=geometry(h,X)[1];V=(p@(X*X)-(mu*mu)).mean(axis=1)
    return 100*(1-V/base),R
def avg(v):return float(np.mean(v))
def arm(axes,equal):
    Xa=Xall[:,axes];hc=np.ones(len(ALL))/len(ALL);c0=float(score(sig(A)[None,:],hc,Xa)[0]);led=[];fine_sign=collections.Counter()
    for pa,e in sorted(cells.items()):
        sp=sorted(hs[pa]);ix=np.array([idx[s] for s in sp]);n=len(ix)
        if n<5:continue
        X=Xa[ix];h=np.array([1 if equal else hs[pa][s] for s in sp],dtype=float);h/=h.sum();a=A[ix]
        z=np.array([[(v[i]-env[f]['mean'])/env[f]['sd'] for i,f in enumerate(('canopy','profile'))] for v in e])
        b=Bcoef[ix];components=np.einsum('cf,skf->cks',z,b)
        eta=a+components.sum(axis=1);q=sig(eta);q0=sig(a)[None,:]
        full=score(q,h,X);ref=float(score(q0,h,X)[0])
        cq=sig(A+np.einsum('cf,skf->cks',z,Bcoef).sum(axis=1));ce=score(cq,hc,Xa)
        comp=.5*((ref-c0)+(full-ce));environment=.5*((ce-c0)+(full-ref))
        update('factorial',full-c0-comp-environment)
        within,between=guild(q,h,X,G[ix])
        wing,call,diet=shap(components,a,h,X)
        envparts=np.einsum('cf,sf->cfs',z,b.sum(axis=1))
        canopy,profile=shap(envparts,a,h,X)
        m=q@h;ok=(m>=.1)&(1-m>=.1)
        Lu,Ru=loss(q,h,X,.5,'upper');Ll,Rl=loss(q,h,X,.5,'lower')
        if np.any(ok):
            bu,ru=loss(q[ok],h,X,.1/m[ok],'upper');bl,rl=loss(q[ok],h,X,.1/(1-m[ok]),'lower')
            update('equal_mass',ru-.9);update('equal_mass',rl-.9)
            # independently reconstruct Rao from pairwise squared distances for first eligible cell
            D=((X[:,None,:]-X[None,:,:])**2).mean(axis=2);w=h*(1-.1/m[ok][0]*q[ok][0]);w/=w.sum()
            update('rao_pair',100*(1-w@D@w/(h@D@h))-bu[0])
        else:bu=bl=np.array([])
        both=np.any(G[ix]) and np.any(~G[ix]);eqg=None
        if both:
            hh=h.copy()
            for k in (False,True):
                zix=G[ix]==k;hh[zix]*=.5/h[zix].sum()
            eqg=score(q,hh,X)
        vals={'E':full,'E_ref':np.full(len(e),ref),'E_common_env':ce,'composition':comp,'environment':environment,'within':within,'between':between,'wing':wing,'call':call,'diet':diet,'canopy_effect':canopy,'profile_effect':profile,'upper50_loss':Lu,'lower50_loss':Ll,'upper50_mass':Ru,'lower50_mass':Rl,'upper_mass':m}
        arow={k:avg(v) for k,v in vals.items()}
        arow.update(parent=pa,lat=avg([x[2] for x in e]),lon=avg([x[3] for x in e]),canopy=avg([x[0] for x in e]),profile=avg([x[1] for x in e]),n=n,cells=len(e),plant_share=float(h@G[ix]),both_guilds=bool(both),E_equal_guild=avg(eqg) if eqg is not None else None,negative_cells=int((full<0).sum()),ref_negative_cells=int(ref<0)*len(e),sign_change_cells=int(((full<0)!=(ref<0)).sum()),opposing_guild_cells=int((within*between<0).sum()),equal_mass_cells=int(ok.sum()),equal_upper_loss=avg(bu) if len(bu) else None,equal_lower_loss=avg(bl) if len(bl) else None,equal_upper_minus_lower=avg(bu-bl) if len(bl) else None,equal_lower_more_vulnerable_cells=int((bu<bl).sum()),E_equal_guild_negative_cells=int((eqg<0).sum()) if eqg is not None else None)
        led.append(arow)
    return c0,led
def summarize(c0,led):
    keys=['E','E_ref','E_common_env','composition','environment','within','between','wing','call','diet','canopy_effect','profile_effect','upper50_loss','lower50_loss','upper50_mass','lower50_mass','upper_mass','plant_share','equal_upper_loss','equal_lower_loss','equal_upper_minus_lower','E_equal_guild']
    out={k:avg([r[k] for r in led if r[k] is not None]) for k in keys}
    C=np.array([r['composition'] for r in led]);Z=np.array([r['environment'] for r in led]);Y=np.array([r['E'] for r in led]);v=Y.var()
    cov=lambda a,b:avg((a-a.mean())*(b-b.mean()))
    update('variance',cov(C,Y)+cov(Z,Y)-v)
    out.update(common_ref=c0,parents=len(led),cells=sum(r['cells'] for r in led),negative_parents=sum(r['E']<0 for r in led),ref_negative_parents=sum(r['E_ref']<0 for r in led),sign_change_parents=sum((r['E']<0)!=(r['E_ref']<0) for r in led),negative_cells=sum(r['negative_cells'] for r in led),ref_negative_cells=sum(r['ref_negative_cells'] for r in led),sign_change_cells=sum(r['sign_change_cells'] for r in led),opposing_guild_cells=sum(r['opposing_guild_cells'] for r in led),both_guild_parents=sum(r['both_guilds'] for r in led),equal_mass_cells=sum(r['equal_mass_cells'] for r in led),equal_lower_more_vulnerable_cells=sum(r['equal_lower_more_vulnerable_cells'] for r in led),variance_shares={'composition':cov(C,Y)/v,'environment':cov(Z,Y)/v},E_quantile=np.quantile(Y,[0,.05,.5,.95,1]).tolist(),E_equal_guild_negative_parents=sum(r['E_equal_guild'] is not None and r['E_equal_guild']<0 for r in led))
    quad=collections.defaultdict(list)
    for r in led:quad[('tall' if r['canopy']>=env['canopy']['mean'] else 'short')+'_'+('upper_vegetation' if r['profile']>=env['profile']['mean'] else 'lower_vegetation')].append(r)
    out['forest_context']={k:{'parents':len(v),**{j:avg([r[j] for r in v]) for j in ['E','E_ref','within','between','composition','environment','plant_share','canopy_effect','profile_effect']},'negative_parents':sum(r['E']<0 for r in v)} for k,v in quad.items()}
    out['lowest_parents']=sorted(led,key=lambda r:r['E'])[:3]
    return out
out={};ledgers={}
for name,axes,equal in [('joint',[0,1,2],False),('ARPF',[0,1],False),('joint_equalH',[0,1,2],True),('ARPF_equalH',[0,1],True)]:
    c0,led=arm(axes,equal);assert len(led)==487 and sum(x['cells'] for x in led)==18595
    out[name]=summarize(c0,led);ledgers[name]=led
    print('RESULT',name,json.dumps(out[name]),flush=True)
assert all(v<1e-8 for v in errors.values()),errors
assert abs(out['joint']['upper50_loss']-7.208055010385037)<1e-9
assert abs(out['joint']['lower50_loss']+6.6048782553718235)<1e-9
print('RFD4_AUDIT',json.dumps(dict(errors=errors,checks=counts)),flush=True)
pathlib.Path('rfd4_results.json').write_text(json.dumps(dict(results=out,audit=dict(errors=errors,checks=counts)),indent=2,allow_nan=False))
pathlib.Path('rfd4_parents.json').write_text(json.dumps(ledgers,allow_nan=False))
