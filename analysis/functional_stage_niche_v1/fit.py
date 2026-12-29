"""Fixed physical hypotheses, held-out predictions; no measured probability of detection/capture."""
from pathlib import Path
import hashlib,json,sys
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
from scipy.stats import spearmanr
import xml.etree.ElementTree as ET
P=Path(__file__).resolve().parent
A=Path(sys.argv[1]) if len(sys.argv)>1 else P.parents[2]/'artifacts/functional_niche_v1'
BASE=['log_mass','log_f','log_ar','log_wl']
ENV=['low','high','rh99','pgap']
ORD=['Coleoptera','Diptera','Hymenoptera','Lepidoptera']
TS=np.array([-40.,-20.,-5.])
def alpha(f,temp=25,rh=70):
    """ISO-type atmospheric absorption in dB/m at nominal pressure; f is kHz."""
    f=np.asarray(f)*1000;T=temp+273.15;T0=293.15
    h=rh*10**(-6.8346*(273.16/T)**1.261+4.6151)
    frO=24+4.04e4*h*(.02+h)/(.391+h)
    frN=(T/T0)**(-.5)*(9+280*h*np.exp(-4.17*((T/T0)**(-1/3)-1)))
    return 8.686*f*f*(1.84e-11*(T/T0)**.5+(T/T0)**(-2.5)*(0.01275*np.exp(-2239.1/T)/(frO+f*f/frO)+0.1068*np.exp(-3352/T)/(frN+f*f/frN)))
def sonar_range(f,ts,sl=125.,temp=25,rh=70):
    """Reference sonar equation: SL at 0.1m, two-way spreading, 20 dB target threshold.
    Approximate index. No individual hearing thresholds or actual directional source levels."""
    f,ts,sl=np.broadcast_arrays(f,ts,sl)
    lo=np.full(f.shape,.001);hi=np.full(f.shape,200.);aa=alpha(f,temp,rh)
    for _ in range(50):
        mid=(lo+hi)/2
        signal=sl+ts-40*np.log10(mid/.1)-2*aa*mid
        lo=np.where(signal>20,mid,lo);hi=np.where(signal>20,hi,mid)
    return (lo+hi)/2
def add_phys(d,sl=125.,temp=25,rh=70):
    x=d.copy()
    x['log_mass']=np.log(x.mass_g);x['log_f']=np.log(x.peak_frequency_khz);x['log_ar']=np.log(x.aspect_ratio);x['log_wl']=np.log(x.wing_loading_N_m2)
    span=np.sqrt(x.aspect_ratio*x.mass_g*.001*9.81/x.wing_loading_N_m2)
    vs=np.sqrt(2*x.wing_loading_N_m2/(1.2*1.5));turn=vs**2/9.81
    x['span']=span;x['v_min']=vs;x['turn_radius']=turn;x['clearance']=span+2*turn
    radii=sonar_range(x.peak_frequency_khz.to_numpy()[:,None],TS[None,:],sl,temp,rh)
    for j,k in enumerate(['r_small','r_medium','r_large']):x[k]=radii[:,j]
    x['log_range']=np.log(np.mean(radii**2,axis=1));x['log_range_ratio']=np.log(radii[:,2]/radii[:,0])
    x['log_clearance']=np.log(x.clearance);x['log_turn']=np.log(x.turn_radius)
    if 'low' in x:
        for l in ('low','high'):
            v=x[l].to_numpy()[:,None]
            x['D_'+l]=np.log(np.mean((radii/(1+radii*v))**2,axis=1))
            x['C_'+l]=-x[l]*x.clearance
        x['D']=x.D_high-x.D_low;x['C']=x.C_high-x.C_low;x['delta_clutter']=x.low-x.high
    return x
def logloss(y,p):
    p=np.clip(p,1e-9,1-1e-9)
    return -(y*np.log(p)+(1-y)*np.log1p(-p))
def fit(tr,te,feat,lam=.5,inter=(),sign=(),weight='forest'):
    a=tr[feat].to_numpy(float);b=te[feat].to_numpy(float)
    mu=a.mean(0);sd=a.std(0);sd[sd<1e-9]=1
    a=(a-mu)/sd;b=(b-mu)/sd
    j={k:i for i,k in enumerate(feat)}
    ax=[np.ones(len(tr)),a];bx=[np.ones(len(te)),b]
    for u,v in inter:ax.append(a[:,j[u]]*a[:,j[v]]);bx.append(b[:,j[u]]*b[:,j[v]])
    a=np.column_stack(ax);b=np.column_stack(bx)
    y=tr.y.to_numpy(float)
    w=(1/tr.groupby(weight)[weight].transform('size')/tr[weight].nunique()).to_numpy(float)
    pen=np.r_[0,np.ones(a.shape[1]-1)]
    def fun(v):
        eta=a@v
        return w@(np.logaddexp(0,eta)-y*eta)+lam/2*np.dot(pen*v,v),a.T@(w*(expit(eta)-y))+lam*pen*v
    bounds=[(None,None)]*a.shape[1]
    for u in sign:bounds[j[u]+1]=(0,None)
    r=minimize(fun,np.zeros(a.shape[1]),jac=True,bounds=bounds,method='L-BFGS-B',options={'maxiter':500,'gtol':1e-8,'ftol':1e-12})
    if not r.success:
        # Retry the same convex objective with an independent bounded optimizer.
        r=minimize(fun,np.zeros(a.shape[1]),jac=True,bounds=bounds,method='SLSQP',options={'maxiter':1000,'ftol':1e-11})
    if not r.success:raise RuntimeError(str(r.message)+str(feat))
    return expit(b@r.x)
def mkpred(out,df,models,typ,scen,lam):
    # Separate observation method and held support.
    for method,qq in df.groupby('method'):
        for split in ['forest','joint']:
            for hold,te in qq.groupby('forest' if split=='forest' else ['forest','genus']):
                if split=='joint':
                    forest,g=hold;tr=qq[qq.forest.ne(forest)&qq.genus.ne(g)]
                    assert not set(tr.genus)&set(te.genus)
                else:forest=hold;tr=qq[qq.forest.ne(forest)]
                assert forest not in set(tr.forest)
                if tr.forest.nunique()<3 or tr.bat.nunique()<5:continue
                for model,(feat,inter,sign) in models.items():
                    pp=fit(tr,te,feat,lam,inter,sign)
                    for rr,p in zip(te.itertuples(),pp):
                        out.append([typ,scen,lam,method,split,rr.forest,rr.bat,rr.genus,rr.n,rr.y,model,p,logloss(rr.y,p),tr.forest.nunique(),tr.bat.nunique()])
def spec(f,inter=(),sign=()):return f,inter,sign
if __name__=='__main__':
    macro=pd.read_csv(P/'macro_cases.csv');env=pd.read_csv(P/'gedi_profiles.csv')
    phys=add_phys(macro)
    phys.to_csv(P/'physical_species.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    out=[]
    m0={'intercept':spec([]),'direct':spec(BASE),'sound_descriptor':spec(BASE+['log_range','log_range_ratio']),'flight_descriptor':spec(BASE+['log_clearance','log_turn']),'joint_descriptor':spec(BASE+['log_range','log_range_ratio','log_clearance','log_turn'])}
    for lam in [.1,.5,2.]:mkpred(out,phys,m0,'all_forest_descriptor','standard',lam)
    # Also use a consistent common support across primary context/sensitivity variants when possible; native context supports reported.
    d=BASE+ENV
    models={'intercept':spec([]),'direct':spec(BASE),'direct_structure':spec(d),'trait_x_structure':spec(d+['delta_clutter'],[(x,'delta_clutter') for x in BASE]),'sound_stage':spec(d+['D']),'flight_stage':spec(d+['C']),'both_stages':spec(d+['D','C']),'both_positive':spec(d+['D','C'],sign=['D','C'])}
    for sup,sl,climate,scenario in [('5km',125,(25,70),'standard'),('5km',110,(25,70),'SL110'),('5km',140,(25,70),'SL140'),('2km',125,(25,70),'radius2km'),('highQ',125,(25,70),'highQ'),('5km',125,(15,90),'cool_humid'),('5km',125,(30,40),'warm_dry')]:
        ctx=env[(env.support==sup)&env.eligible].drop(columns=['support','eligible'])
        z=add_phys(macro.merge(ctx,on='forest',validate='many_to_one'),sl,*climate)
        if scenario=='standard':z.to_csv(P/'gedi_cases.csv.gz',index=False,compression={'method':'gzip','mtime':0})
        for lam in ([.1,.5,2.] if scenario=='standard' else [.5]):mkpred(out,z,models,'gedi_context',scenario,lam)
        # keep nominal >=20m landscape canopy height sensitivity to assess fixed upper band
        if scenario=='standard':
            mkpred(out,z[z.mean_canopy_ge20],models,'gedi_context','canopy_ge20',.5)
    pred=pd.DataFrame(out,columns=['analysis','scenario','ridge','method','split','forest','bat','genus','events','y','model','p','loss','train_forests','train_species'])
    pred.to_csv(P/'macro_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    key=['analysis','scenario','ridge','method','split','model','forest']
    fs=pred.groupby(key).agg(loss=('loss','mean'),pairs=('bat','size'),events=('events','sum')).reset_index()
    fs.to_csv(P/'forest_scores.csv',index=False)
    fout=fs.groupby(key[:-1]).agg(loss=('loss','mean'),forests=('forest','nunique'),pairs=('pairs','sum'),events=('events','sum')).reset_index()
    fout.to_csv(P/'macro_scores.csv',index=False)
    g=[]
    for key0,gg in fs.groupby(key[:-2]):
        base='direct_structure' if key0[0]=='gedi_context' else 'direct'
        piv=gg.pivot(index='forest',columns='model',values='loss')
        for arm in [c for c in piv.columns if c!=base]:
            pair=piv[[base,arm]].dropna();gain=pair[base]-pair[arm]
            delete=[gain.drop(index=i).mean() for i in gain.index] if len(gain)>1 else [np.nan]
            g.append([*key0,base,arm,gain.mean(),int((gain>0).sum()),len(gain),min(delete),max(delete)])
    pd.DataFrame(g,columns=key[:-2]+['baseline','model','gain','wins','forests','delete_min','delete_max']).to_csv(P/'macro_gains.csv',index=False)
    # Local measured order counts; independently compiled within-order size quantiles only.
    L=add_phys(pd.read_csv(P/'local_cases.csv'))
    Q=pd.read_csv(P/'prey_size_quantiles.csv').pivot(index='order',columns='quantile',values='size_mm').loc[ORD].to_numpy()
    w={}
    for r in L.drop_duplicates('bat').itertuples():
        # The Rayleigh-like transition is a physics-inspired prior, not measured target strength.
        lam_mm=343/r.peak_frequency_khz
        ts=np.clip(-20+20*np.log10(Q/10)+40*np.log10(np.minimum(1,np.pi*Q/lam_mm)),-60,0)
        rad=sonar_range(r.peak_frequency_khz,ts)
        v=(rad**2).mean(1);w[r.bat]=v/v.mean()
    U=L[['u_'+o for o in ORD]].to_numpy();V=L[['l_'+o for o in ORD]].to_numpy()
    L['total']=np.log((U.sum(1)+.5)/(V.sum(1)+.5))
    L['openness']=(L['u_Clear_canopy_%']-L['l_Clear_canopy_%'])/100
    L['access']=L.clearance*L.openness
    for idx,r in L.iterrows():
        v=w[r.bat];L.loc[idx,'specific']=np.log((U[idx]@v+.5)/(V[idx]@v+.5))-r.total
    L.to_csv(P/'local_physical.csv',index=False)
    localout=[]
    for cohort in ['all','stable']:
        Z=L if cohort=='all' else L[L.positive_plots.ge(3)]
        for (plot,genus),te in Z.groupby(['Plot','genus']):
            tr=Z[Z.Plot.ne(plot)&Z.genus.ne(genus)].copy();te=te.copy()
            assert not set(tr.bat)&set(te.bat)
            if tr.bat.nunique()<2:continue
            wg=np.mean([w[b] for b in tr.bat.unique()],axis=0)
            for q in [tr,te]:
                up=q[['u_'+o for o in ORD]].to_numpy();lo=q[['l_'+o for o in ORD]].to_numpy()
                q['generic']=np.log((up@wg+.5)/(lo@wg+.5))-q.total
            base=BASE+['openness','total'];fs={'direct':spec(base),'generic_detect':spec(base+['generic']),'sound':spec(base+['specific']),'capture_access':spec(base+['access']),'both':spec(base+['specific','access']),'both_positive':spec(base+['specific','access'],sign=['specific','access']),'generic_plus_both':spec(base+['generic','specific','access'])}
            for lam in [.1,.5,2.]:
                for model,(f,i,s) in fs.items():
                    pp=fit(tr,te,f,lam,i,s,'bat')
                    for rr,p in zip(te.itertuples(),pp):localout.append([cohort,lam,rr.Plot,rr.bat,rr.genus,rr.n,rr.y,model,p,logloss(rr.y,p),tr.bat.nunique()])
    local=pd.DataFrame(localout,columns=['cohort','ridge','plot','bat','genus','passes','y','model','p','loss','train_species'])
    local.to_csv(P/'local_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    local.groupby(['cohort','ridge','model','bat']).agg(loss=('loss','mean'),pairs=('plot','size'),passes=('passes','sum')).reset_index().groupby(['cohort','ridge','model']).agg(loss=('loss','mean'),species=('bat','nunique'),pairs=('pairs','sum'),passes=('passes','sum')).reset_index().to_csv(P/'local_scores.csv',index=False)
    # Reconstruct famous benchmark from actual published XML table, not inferred from text or figures.
    src=A/'raw/surlykke_plos';root=ET.parse(src)
    tabs={q.get('id'):[[''.join(c.itertext()).strip() for c in row] for row in q.findall('.//tr')] for q in root.findall('.//table-wrap')}
    t1=tabs['pone-0002036-t001']; t2=tabs['pone-0002036-t002']
    names=['molossus_molossus','cormura_brevirostris','centronycteris_centralis','saccopteryx_bilineata','saccopteryx_leptura','pteronotus_gymnonotus','lasiurus_ega','noctilio_leporinus','noctilio_albiventris']
    # exclude two Myotis lacking Table 2 range estimates. use median published max-energy frequency where multiple calls, and *maximum* of long range source levels.
    fields=[row for row in t1[3:] if row[0].replace(' ','') in set(t2[0][1:])]
    assert len(fields)==len(names)==9
    bk=[]
    for i,(r,bat) in enumerate(zip(fields,names)):
        freq=float(np.median([float(v) for v in r[1].split()]))
        sl=float(r[5].split('*')[-1])
        for j,ts in enumerate(TS):
            ref=float(t2[j+1][i+2]);actual=float(sonar_range(freq,ts,sl));generic=float(sonar_range(freq,ts,125))
            bk.append([bat,freq,sl,ts,ref,actual,generic])
    bench=pd.DataFrame(bk,columns=['bat','frequency_median_khz','measured_max_SL_dB','target_strength_dB','published_model_range_m','our_model_range_m','fixed_SL_range_m'])
    bench.to_csv(P/'sonar_benchmark.csv',index=False)
    print('sonar modeled benchmark MAE measured SL',np.abs(bench.published_model_range_m-bench.our_model_range_m).mean(),'fixed SL',np.abs(bench.published_model_range_m-bench.fixed_SL_range_m).mean(),'source SHA',hashlib.sha256(src.read_bytes()).hexdigest())
    print('macro primary:');print(fout[(fout.scenario=='standard')&(fout.ridge==.5)].to_string(index=False))
    print('local:');print(pd.read_csv(P/'local_scores.csv').query('ridge==0.5').to_string(index=False))
