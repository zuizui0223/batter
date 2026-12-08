"""PCC10: exact matched acoustic gap contrast. Not a canopy-height replication."""
from pathlib import Path
import importlib.util,hashlib,io,json,zipfile,csv,sys
import numpy as np,pandas as pd
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('pcc2',HERE.parent/'phylogenetic_gradient_pcc2'/'gradient.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
CODES={'Pnat':'pipistrellus_nathusii','Ppyg':'pipistrellus_pygmaeus','Vmur':'vespertilio_murinus','Mnat':'myotis_nattereri','Mdas':'myotis_dasycneme','Bbar':'barbastella_barbastellus','Mdau':'myotis_daubentonii','Ppip':'pipistrellus_pipistrellus','Enil':'eptesicus_nilssonii','Nlei':'nyctalus_leisleri','Nnoc':'nyctalus_noctula','Eser':'eptesicus_serotinus','Malc':'myotis_alcathoe'}
HASH={'erasmy_species_act.csv':'4c15238f71d03c29ea431cd1c213e5d1482c24af6c9452d46c37d6b9223668d7','erasmy_guildact.csv':'db11b3f442c5b192bcf02440b53df649f747de6e9296d3f3bec902cd9ccf40a3','erasmy_README_verticalstrat_models.txt':'7fd0476274201fe74490f0454888dd8a5f9c90a841a577e3e6f4c0a8b366f5b3'}
def source(archive):
    raw,e,K=m.read()
    b=archive.read_bytes()
    assert hashlib.sha256(b).hexdigest()=='671ab124e61a3149d0fd7aec0099c9c3aec451f4459b2c3b90af442764b04473'
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        data={}
        for name,h in HASH.items():
            members=[a for a in z.namelist() if Path(a).name==name];assert len(members)==1
            q=z.read(members[0]);assert hashlib.sha256(q).hexdigest()==h
            data[name]=q.decode('utf-8-sig')
    s=data['erasmy_species_act.csv']
    d=pd.read_csv(io.StringIO(s),sep=csv.Sniffer().sniff(s[:10000],delimiters=',;\t').delimiter)
    assert len(d)==388 and d.plot_def.nunique()==8
    assert not d.duplicated(['plot_def','date','structure','height']).any()
    assert set(d.structure)=={'closed canopy','gap'} and set(d.height)=={'low','mid','high'}
    assert d.groupby('plot_def').habitat.nunique().eq(1).all()
    assert np.isfinite(d[list(CODES)]).all().all() and d[list(CODES)].ge(0).all().all()
    assert np.allclose(d[list(CODES)],np.round(d[list(CODES)]))
    p=HERE.parent/'resource_access_context_pcc5'/'sources'/'traits.csv';a=p.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(a)).encode()+bytes(1)+a).hexdigest()=='4918c802c8eced5472e6e6bf791ee597abd6973f'
    t=pd.read_csv(io.BytesIO(a));t=t[t.adult_mass_g.gt(0)]
    assert not t.species.duplicated().any()
    mass=t.set_index('species').adult_mass_g.to_dict()
    with np.load(m.P/'node_ages.npz',allow_pickle=False) as n:tips={s:i for i,s in enumerate(n['names'].tolist())}
    eligible={code:sp for code,sp in CODES.items() if sp in mass and sp in tips}
    assert len(eligible)>0
    levels={('closed canopy','low'),('closed canopy','high'),('gap','low'),('gap','high')}
    paired=[]
    for (plot,date),a in d[d.height.isin(['low','high'])].groupby(['plot_def','date']):
        if len(a)==4 and set(zip(a.structure,a.height))==levels:paired.append(a)
    q=pd.concat(paired)
    counts=q.groupby('plot_def').date.nunique().to_dict()
    q=q[q.plot_def.isin([k for k,v in counts.items() if v>=3])]
    x=[]
    for plot,a in q.groupby('plot_def'):
        z=a.groupby(['structure','height'])[list(eligible)].sum()
        for code,sp in eligible.items():
            row=dict(plot=plot,species=sp,tip=tips[sp],mass=float(np.log(mass[sp])),mass_g=float(mass[sp]),nights=int(a.date.nunique()))
            for lab,st in [('C','closed canopy'),('G','gap')]:
                for h in ['low','high']:row[lab+h]=int(z.loc[(st,h),code])
            x.append(row)
    return pd.DataFrame(x),K,dict(total_rows=len(d),total_plots=d.plot_def.nunique(),paired_nights={str(k):int(v) for k,v in counts.items()},matched_rows=len(q),trait_codes=eligible,unmatched_codes={c:s for c,s in CODES.items() if c not in eligible},all_source_plot_species=x)
def panel(d,minimum,cap,exclude_e1=False):
    a=d.copy()
    if exclude_e1:a=a[a['plot']!='E1']
    a=a[(a.Clow+a.Chigh>=minimum)&(a.Glow+a.Ghigh>=minimum)].copy()
    pre=dict(rows=len(a),taxa=a.species.nunique(),plots=a['plot'].nunique())
    while True:
        n=len(a)
        a=a[a.groupby('species')['plot'].transform('nunique')>=2]
        a=a[a.groupby('plot').species.transform('nunique')>=3]
        if len(a)==n:break
    a=a.reset_index(drop=True)
    for lab in ['C','G']:
        total=a[lab+'high']+a[lab+'low']
        n=np.minimum(total,cap)
        a[lab+'h']=a[lab+'high']*n/total+.5;a[lab+'l']=a[lab+'low']*n/total+.5
    a['y']=np.log(a.Gh/a.Gl)-np.log(a.Ch/a.Cl)
    a['v']=1/a.Gh+1/a.Gl+1/a.Ch+1/a.Cl
    support=dict(rows=len(a),taxa=a.species.nunique(),plots=a['plot'].nunique(),species=sorted(a.species.unique()),plots_detail={str(k):int(v) for k,v in a.groupby('plot').species.nunique().items()},pre=pre)
    support['gate']=bool(support['rows']>=20 and support['taxa']>=6 and support['plots']>=5)
    return a,support
def fit(tr,te,K,mass_term):
    plots=sorted(tr['plot'].unique());u=tr.drop_duplicates('species').mass
    mean=float(u.mean());sd=float(u.std(ddof=0));assert sd>1e-12
    def X(a):
        p=(a['plot'].to_numpy()[:,None]==np.array(plots)[None,:]).astype(float)
        return np.column_stack([p,(a.mass.to_numpy()-mean)/sd]) if mass_term else p
    x=X(tr);xt=X(te);n,p=x.shape
    assert np.linalg.matrix_rank(x)==p and np.linalg.cond(x)<1e8
    def ker(a,b):
        P=K[np.ix_(a.tip.to_numpy(),b.tip.to_numpy())]
        S=(a.tip.to_numpy()[:,None]==b.tip.to_numpy()).astype(float)
        F=(a['plot'].to_numpy()[:,None]==b['plot'].to_numpy()).astype(float)
        return np.stack([P,S,P*F,S*F])
    mats=ker(tr,tr);eye=np.eye(n);y=tr.y.to_numpy();v=tr.v.to_numpy()
    def obj(t,details=False):
        C=np.einsum('i,ijk->jk',t,mats);C[np.diag_indices(n)]+=v
        L=cho_factor(C,lower=True,check_finite=False);U=cho_solve(L,x,check_finite=False);cy=cho_solve(L,y,check_finite=False)
        A=x.T@U;LA=cho_factor(A,lower=True,check_finite=False);Ai=cho_solve(LA,np.eye(p),check_finite=False)
        beta=Ai@(x.T@cy);al=cy-U@beta
        val=.5*(2*np.log(np.diag(L[0])).sum()+2*np.log(np.diag(LA[0])).sum()+y@al)
        if details:return val,L,U,Ai,beta,al
        inv=cho_solve(L,eye,check_finite=False)
        grad=.5*np.einsum('ij,kij->k',inv-U@Ai@U.T-np.outer(al,al),mats)
        return val,grad
    opts=[minimize(obj,a,jac=True,bounds=[(0,None)]*4,method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-7,'maxiter':2000}) for a in [[1,.2,.8,.2],[.2,.8,.2,.8]]]
    kkt=[float(np.max(np.abs(np.where(r.x<1e-8,np.minimum(r.jac,0),r.jac)))) for r in opts]
    gap=abs(opts[0].fun-opts[1].fun)
    if gap>1e-5 or max(kkt)>1e-4:raise RuntimeError((gap,kkt,[str(r.message) for r in opts]))
    r=min(opts,key=lambda r:r.fun);val,L,U,Ai,beta,al=obj(r.x,True)
    z=dict(t=r.x.tolist(),val=float(val),kkt=max(kkt),gap=float(gap),mass_mean=mean,mass_sd=sd,condition=float(np.linalg.cond(x)),pred=[])
    if mass_term:
        b=float(beta[-1]);se=float(np.sqrt(Ai[-1,-1]));z['coef']=dict(estimate=b,se=se,lo=b-1.96*se,hi=b+1.96*se,per_doubling=b*np.log(2)/sd)
    if len(te):
        cross=np.einsum('i,ijk->jk',r.x,ker(te,tr))
        pred=xt@beta+cross@al
        q=te[['plot','species','y']].copy();q['pred']=pred
        z['pred']=q.to_dict('records')
    return z
def score(folds,total):
    by=[];rows=0
    for p,res in folds.items():
        a=pd.DataFrame(res['A']['pred']).set_index('species');b=pd.DataFrame(res['B']['pred']).set_index('species')
        assert a.index.equals(b.index) and np.allclose(a.y,b.y)
        y=a.y.to_numpy();y-=y.mean();r={'plot':p,'n':len(a)}
        for name,z in [('A',a),('B',b)]:
            p0=z.pred.to_numpy();p0-=p0.mean()
            r[name]=dict(mse=float(np.mean((y-p0)**2)),mae=float(np.mean(abs(y-p0))))
        by.append(r);rows+=len(a)
    if not by:return None
    out=dict(rows=rows,coverage=rows/total,plots=len(by),by_plot=by,means={},gains={})
    for k in ['mse','mae']:
        out['means'][k]={m:float(np.mean([r[m][k] for r in by])) for m in ['A','B']}
        d=np.array([r['A'][k]-r['B'][k] for r in by])
        out['gains'][k]=dict(gain=float(d.mean()),wins=int((d>1e-6).sum()),losses=int((d< -1e-6).sum()),loo_min=float(min(np.delete(d,i).mean() for i in range(len(d)))) if len(d)>1 else None)
    out['gate']=bool(len(by)>=5 and out['coverage']>=.8 and out['gains']['mse']['gain']>1e-6 and out['gains']['mse']['wins']>len(by)/2 and out['gains']['mae']['gain']>=-1e-6 and out['gains']['mse']['loo_min']>1e-6)
    vals=[v['B']['coef']['estimate'] for v in folds.values()]
    out['fold_coef_range']=[min(vals),max(vals)]
    return out
def main():
    data,K,audit=source(Path(sys.argv[1]));print('SOURCE',json.dumps({k:v for k,v in audit.items() if k!='all_source_plot_species'}),flush=True)
    out={}
    for tag,minimum,cap,exclude in [('primary',5,30,False),('min1',1,30,False),('min10',10,30,False),('cap100',5,100,False),('nonE1',5,30,True)]:
        d,s=panel(data,minimum,cap,exclude);res={'support':s,'full':{},'folds':{},'failures':[],'summary':None}
        if s['gate']:
            for name,mt in [('A',False),('B',True)]:
                try:res['full'][name]=fit(d,d.iloc[0:0],K,mt)
                except Exception as ex:res['failures'].append(dict(fold='full',model=name,error=str(ex)))
            for p in sorted(d['plot'].unique()):
                tr=d[d['plot']!=p];te=d[(d['plot']==p)&d.species.isin(tr.species)]
                if len(te)<3:continue
                try:res['folds'][p]={k:fit(tr,te,K,mt) for k,mt in [('A',False),('B',True)]}
                except Exception as ex:res['failures'].append(dict(fold=p,error=str(ex)))
            if not res['failures']:res['summary']=score(res['folds'],len(d))
        else:res['stop']='support'
        out[tag]=res
        print('RESULT',tag,json.dumps({k:v for k,v in res.items() if k!='folds'}),flush=True)
    (HERE/'PCC10_RESULT.json').write_text(json.dumps(dict(source=audit,results=out),indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1):main()
