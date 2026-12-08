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
audit=collections.defaultdict(float);checks=collections.Counter()
def match(a,h,target):
    # all scenarios preserve logit spacings, common shift only.
    l=np.full(a.shape[:-1],-40.);r=np.full(a.shape[:-1],40.)
    for i in range(40):
        m=(l+r)*.5
        z=sig(a+m[...,None])@h
        good=z<target
        l=np.where(good,m,l);r=np.where(good,r,m)
    shift=(l+r)*.5;q=sig(a+shift[...,None])
    audit['mass_match']=max(audit['mass_match'],float(np.max(np.abs(q@h-target))))
    checks['mass_match']+=int(q.size/q.shape[-1])
    return q
def metrics(q,h,X,base,mu,side,d):
    f=q if side=='upper' else 1-q
    w=h*(1-d*f);mass=w.sum(axis=-1);w=w/mass[...,None]
    m=w@X;rao=2*((w@(X*X)).mean(axis=-1)-(m*m).mean(axis=-1))
    loss=100*(1-rao/base);shift=np.sqrt(((m-mu)**2).mean(axis=-1))
    return np.concatenate([loss[...,None],shift[...,None],(m-mu),mass[...,None]],axis=-1)
def arm(name,equal=False):
    tr,cols=traits[name];out=[];rng=np.random.default_rng(120812)
    for pa,e in sorted(cells.items()):
        sp=sorted(set(hs[pa])&set(tr))
        if len(sp)<5:continue
        X=np.array([tr[s] for s in sp]);h=np.array([1 if equal else hs[pa][s] for s in sp]);h=h/h.sum()
        mu=h@X;base=2*((h@(X*X)).mean()-(mu*mu).mean())
        if base<=1e-10:continue
        eta=logits(sp,e);q=sig(eta);target=q@h
        order=np.argsort([float(M[s]['alpha']) for s in sp],kind='stable')
        f=np.empty_like(eta);f[:,order]=np.sort(eta,axis=1)
        fq=match(f,h,target)
        audit['logit_multiset']=max(audit['logit_multiset'],float(np.max(np.abs(np.sort(f,axis=1)-np.sort(eta,axis=1)))))
        # fixed reference rank, quantify actual local pair agreement
        i,j=np.triu_indices(len(sp),1);ar=np.array([float(M[s]['alpha']) for s in sp])
        prod=(eta[:,i]-eta[:,j])*(ar[i]-ar[j]);rank=np.where(abs(prod)<=1e-12,.5,prod>0).mean(axis=1)
        perms=np.argsort(rng.random((63,len(sp))),axis=1)
        pg=np.tile(np.arange(len(sp)),(63,1))
        for label in (False,True):
            ix=np.flatnonzero([float(M[s]['plant_fraction'])>=.5 if label else float(M[s]['plant_fraction'])<.5 for s in sp])
            if len(ix)>1:pg[:,ix]=ix[np.argsort(rng.random((63,len(ix))),axis=1)]
        # shape draw, fine, species
        rq=match(np.transpose(eta[:,perms],(1,0,2)),h,target)
        gq=match(np.transpose(eta[:,pg],(1,0,2)),h,target)
        # direct pairwise Rao independently on first cell for each parent
        D=((X[:,None,:]-X[None,:,:])**2).mean(axis=-1)
        audit['rao_direct']=max(audit['rao_direct'],abs(float(h@D@h)-base));checks['rao_direct']+=1
        z={'parent':pa,'lat':float(np.mean([x[2] for x in e])),'lon':float(np.mean([x[3] for x in e])),'cells':len(e),'species':len(sp),'rank':float(rank.mean()),'upper_mass':float(target.mean()),'baseline_rao':float(base),'scenarios':{}}
        for side in ('upper','lower'):
            for d in (.5,1):
                arr=[metrics(v,h,X,base,mu,side,d) for v in (q,fq,rq,gq)]
                loss_target=1-d*(target if side=='upper' else 1-target)
                for v in arr:
                    audit['retention']=max(audit['retention'],float(np.max(np.abs(v[...,-1]-loss_target))))
                    checks['retention']+=int(v.size/v.shape[-1])
                # normalized Rao independent direct check after full scenario, first cell
                v=h*(1-d*(q[0] if side=='upper' else 1-q[0]));v/=v.sum()
                audit['rao_direct']=max(audit['rao_direct'],abs(float(v@D@v)-base*(1-arr[0][0,0]/100)));checks['rao_direct']+=1
                a,b,c,g=arr;c0=c.mean(axis=0);g0=g.mean(axis=0)
                names=['rao_loss_pct','centroid_rms']+['shift_'+k for k in cols]+['retained_mass']
                outv={label:dict(zip(names,np.mean(v,axis=0).tolist())) for label,v in [('full',a),('fixed_order',b),('random',c0),('guild_random',g0)]}
                for label,v in [('full_minus_random',a-c0),('fixed_minus_random',b-c0),('full_minus_fixed',a-b),('full_minus_guild_random',a-g0)]:
                    outv[label]=dict(zip(names,np.mean(v,axis=0).tolist()))
                    outv[label]['positive_loss_fraction']=float((v[:,0]>1e-10).mean())
                z['scenarios'][side+str(d)]=outv
        out.append(z)
    return out
def summary(rows):
    keys=rows[0]['scenarios'].keys()
    out={'parents':len(rows),'cells':sum(x['cells'] for x in rows),'rank':float(np.mean([r['rank'] for r in rows])),'upper_mass':float(np.mean([r['upper_mass'] for r in rows])),'scenarios':{}}
    for sc in keys:
        labels=rows[0]['scenarios'][sc].keys()
        o={}
        for label in labels:
            keys2=rows[0]['scenarios'][sc][label].keys()
            o[label]={k:float(np.mean([r['scenarios'][sc][label][k] for r in rows])) for k in keys2}
            if 'minus' in label:
                v=np.array([r['scenarios'][sc][label]['rao_loss_pct'] for r in rows])
                o[label]['parent_positive_fraction']=float((v>1e-10).mean())
                o[label]['parent_loss_quantile']=np.quantile(v,[.1,.5,.9]).tolist()
        out['scenarios'][sc]=o
    return out

# Post-outcome algebraic decomposition; no model fit or Monte Carlo replay.
old=json.loads(pathlib.Path('rfd1_results.json').read_text())
parents=json.loads(pathlib.Path('rfd1_parents.json').read_text())
res={};err=0;readback_err=0;checks2=0
for k,led0 in parents.items():
    oldsum=old['summary'][k]
    # readback all saved summaries, including equal-parent and positivity fractions.
    assert len(led0)==oldsum['parents'] and sum(r['cells'] for r in led0)==oldsum['cells']
    for sc,a in oldsum['scenarios'].items():
        for label,o in a.items():
            for metric,v in o.items():
                if metric in ('parent_positive_fraction','parent_loss_quantile'):continue
                x=np.mean([r['scenarios'][sc][label][metric] for r in led0])
                readback_err=max(readback_err,abs(x-v));checks2+=1
    assert readback_err<1e-10,('saved summary',k,readback_err)
    name=k.replace('_equalH','');equal=k.endswith('_equalH');tr,cols=traits[name]
    records=[]
    for r in led0:
        pa=r['parent'];e=cells[pa];sp=sorted(set(hs[pa])&set(tr))
        X=np.array([tr[s] for s in sp]);h=np.array([1 if equal else hs[pa][s] for s in sp]);h=h/h.sum()
        mu=h@X;D=(X-mu)**2;V=h@D;V0=V.mean();eta=logits(sp,e);q=sig(eta);target=q@h
        order=np.argsort([float(M[s]['alpha']) for s in sp],kind='stable');f=np.empty_like(eta);f[:,order]=np.sort(eta,axis=1)
        fq=match(f,h,target)
        row={'parent':pa,'lat':r['lat'],'lon':r['lon'],'cells':len(e),'rank':r['rank'],'scenario':{}}
        for side in ('upper','lower'):
            for d in (.5,1):
                sc=side+str(d);o={}
                for label,v in [('full',q),('fixed_order',fq)]:
                    exposure=v if side=='upper' else 1-v
                    Ebar=exposure@h;R=1-d*Ebar
                    covX=(exposure*h)@(X-mu)
                    covD=(exposure*h)@D-Ebar[:,None]*V
                    delta=-d*covX/R[:,None]
                    peripheral=100*d*covD.mean(axis=1)/(R*V0)
                    centroid=100*(delta**2).mean(axis=1)/V0
                    loss=peripheral+centroid
                    direct=metrics(v,h,X,2*V0,mu,side,d)
                    err=max(err,float(np.max(np.abs(loss-direct[:,0]))),abs(float(loss.mean())-r['scenarios'][sc][label]['rao_loss_pct']))
                    checks2+=len(e)+1
                    absolute=100*(1-R**2*(1-loss/100))
                    assert absolute.min()>=-1e-9
                    pertrait=np.divide(100*(d*covD/R[:,None]+delta**2),V[None,:],out=np.zeros_like(covD),where=V[None,:]>1e-12)
                    vals=dict(loss=float(loss.mean()),peripheral=float(peripheral.mean()),centroid=float(centroid.mean()),absolute_pair_mass_loss=float(absolute.mean()),retained_mass=float(R.mean()),positive_peripheral_fraction=float((peripheral>0).mean()))
                    for i,c in enumerate(cols):
                        # contribution in common denominator, additive across axes
                        vals['contribution_'+c]=float((100*(d*covD[:,i]/R+delta[:,i]**2)/(V0*len(cols))).mean())
                    o[label]=vals
                row['scenario'][sc]=o
        records.append(row)
    summ={}
    for sc in records[0]['scenario']:
        summ[sc]={}
        for label in ('full','fixed_order'):
            zz=[r['scenario'][sc][label] for r in records];keys=zz[0].keys()
            summ[sc][label]={'parent_equal':{a:float(np.mean([r[a] for r in zz])) for a in keys},'fine_equal':{a:float(np.average([r[a] for r in zz],weights=[r['cells'] for r in records])) for a in keys}}
    # add fine-cell-weighted summaries for original random scenarios
    fsummary={}
    for sc in led0[0]['scenarios']:
        fsummary[sc]={}
        for label in ('full','fixed_order','random','guild_random','full_minus_random','full_minus_fixed'):
            fsummary[sc][label]={metric:float(np.average([r['scenarios'][sc][label][metric] for r in led0],weights=[r['cells'] for r in led0])) for metric in ('rao_loss_pct','centroid_rms','retained_mass')}
    res[k]={'decomposition':summ,'fine_equal_original':fsummary}
    print('DECOMP',k,json.dumps(summ),flush=True)
    print('FINE_EQUAL',k,json.dumps(fsummary),flush=True)
assert err<1e-8,('decomposition',err)
print('READBACK_AUDIT',json.dumps(dict(checks=checks2,max_error=err,saved_summary_error=readback_err)),flush=True)
pathlib.Path('rfd1_decomposition.json').write_text(json.dumps(dict(results=res,checks=checks2,max_error=err,saved_summary_error=readback_err),indent=2,allow_nan=False))
