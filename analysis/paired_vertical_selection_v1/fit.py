"""Conditional layer allocation, not diet or population abundance. Python 3 / pandas numpy scipy."""
from pathlib import Path
import hashlib, json, sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import spearmanr
P=Path(__file__).resolve().parent
R=P.parents[1]
A=Path(sys.argv[1]) if len(sys.argv)>1 else P.parents[2]/'artifacts/paired_vertical_v1'
SOURCE_SHA='79e161de69bb1312c60bbdd83bddca8be1f99ccbee755d616a53ac68535250ed'
groups=['LRE','MRE','Ppipi','SRE']
ORD=['Coleoptera','Diptera','Hymenoptera','Lepidoptera','Trichoptera']
B=['mass_g','t3','t5','peak_frequency_khz','call_bandwidth_khz']
W=['t3','t5']; AC=['peak_frequency_khz','call_bandwidth_khz']
ORDER=['c_'+o for o in ORD]
def logloss(y,p):
    p=np.clip(p,1e-9,1-1e-9)
    return -(y*np.log(p)+(1-y)*np.log1p(-p))
def fit(tr,te,features,penalty,interactions=(),weight_key=None):
    a=tr[features].to_numpy(float);b=te[features].to_numpy(float)
    mu=a.mean(0);sd=a.std(0);sd[sd<1e-9]=1
    a=(a-mu)/sd;b=(b-mu)/sd
    ix={v:j for j,v in enumerate(features)}
    aa=[np.ones(len(a)),a];bb=[np.ones(len(b)),b]
    for x,y in interactions:
        aa.append(a[:,ix[x]]*a[:,ix[y]])
        bb.append(b[:,ix[x]]*b[:,ix[y]])
    a=np.column_stack(aa);b=np.column_stack(bb)
    y=tr.y.to_numpy(float)
    w=np.full(len(tr),1/len(tr)) if weight_key is None else (1/tr.groupby(weight_key)[weight_key].transform('size')/tr[weight_key].nunique()).to_numpy(float)
    pen=np.r_[0,np.ones(a.shape[1]-1)]
    def fun(v):
        eta=a@v
        return w@(np.logaddexp(0,eta)-y*eta)+penalty/2*np.dot(pen*v,v), a.T@(w*(expit(eta)-y))+penalty*pen*v
    r=minimize(fun,np.zeros(a.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':500,'gtol':1e-8,'ftol':1e-12})
    assert r.success,r.message
    return expit(b@r.x)
def contrast(u,l): return np.log((u+.5)/(l+.5))
def summarize_swiss(d):
    f=d.groupby(['split','ridge','group','model']).agg(loss=('loss','mean'),units=('plot','size'),plots=('plot','nunique')).reset_index()
    return f
# Swiss source. Only group-exclusive Ppipi is an exact species; all other groups remain labels.
path=A/'mammal_actv_sel.csv';assert hashlib.sha256(path.read_bytes()).hexdigest()==SOURCE_SHA
d=pd.read_csv(path)
d=d[d.group.isin(groups)].copy()
assert d.shape[0]==2112 and d.plot_id.nunique()==33 and d.year.nunique()==2
assert not d.duplicated(['plot_id','group','bin_date','layer']).any()
assert d.groupby(['plot_id','group','bin_date']).layer.nunique().eq(2).all()
assert d.groupby(['plot_id','group','year','layer']).size().eq(4).all()
assert d.groupby(['plot_id','group','year','layer']).prey_n.nunique().eq(1).all()
assert d.groupby(['plot_id','year','layer','bin_date']).total_bins.nunique().eq(1).all()
mask=d.pivot(index=['plot_id','year','bin_date','layer'],columns='group',values='prey_n')
# Audited before fitting: 504/528 date-layer values match; retain Ppipi as distinct.
assert mask.Ppipi.eq(mask.MRE).sum()==504
mask=mask.groupby(['plot_id','year','layer']).first().reset_index()
assert len(mask)==132
q=d.groupby(['plot_id','year','group','layer']).agg(active=('n_active','sum'),bins=('total_bins','sum'),cover=('plant_cover','first'),pai=('PAI_leafoff','first'),ch=('CH_m','first'),chsd=('CH_sd','first'),prey=('prey_n','first')).reset_index()
assert len(q)==528
rows=[]
for (plot,yr,g),ss in q.groupby(['plot_id','year','group']):
    u=ss.set_index('layer').loc['canopy'];l=ss.set_index('layer').loc['understorey']
    m=mask[(mask.plot_id==plot)&(mask.year==yr)].set_index('layer')
    a,b=u.active/u.bins,l.active/l.bins
    row=dict(plot=plot,year=yr,group=g,upper_active=u.active,lower_active=l.active,upper_bins=u.bins,lower_bins=l.bins,y=a/(a+b) if a+b else np.nan,cover=u.cover-l.cover,pai=u.pai-l.pai,ch=(u.ch+l.ch)/2,chsd=(u.chsd+l.chsd)/2)
    for k in groups:
        row[k+'_contrast']=contrast(m.loc['canopy',k],m.loc['understorey',k])
        row[k+'_upper']=m.loc['canopy',k];row[k+'_lower']=m.loc['understorey',k]
    rows.append(row)
L=pd.DataFrame(rows)
assert len(L)==264
L.to_csv(P/'swiss_plot_year.csv',index=False)
X=L.dropna(subset=['y']).copy();scores=[]
core=['cover','pai','ch','chsd']
for g,gg in X.groupby('group'):
    own=g
    for split in ['plot','year']:
        for held,te in gg.groupby(split):
            tr=gg[gg[split]!=held]
            assert set(tr[split]).isdisjoint(te[split])
            models={'intercept':[], 'structure':core, 'matched_prey':core+[own+'_contrast'],'all_masks':core+[k+'_contrast' for k in groups]}
            for k in groups:
                if k!=own:models['alternative_'+k]=core+[k+'_contrast']
            for lam in [.1,.5,2.]:
                for name,fs in models.items():
                    pp=fit(tr,te,fs,lam)
                    for rr,p in zip(te.itertuples(),pp):scores.append([split,lam,g,rr.plot,rr.year,name,rr.y,p,logloss(rr.y,p),len(tr)])
S=pd.DataFrame(scores,columns=['split','ridge','group','plot','year','model','y','p','loss','train_units'])
S.to_csv(P/'swiss_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
SW=summarize_swiss(S)
SW.to_csv(P/'swiss_scores.csv',index=False)
# Between-year contrast: different dates within the same source's assigned resource rounds; no night-wise pseudo replication.
rng=np.random.default_rng(292026)
changes=[]
for g,gg in X.groupby('group'):
    own=g
    wide=gg.pivot(index='plot',columns='year',values=['y',own+'_contrast']).dropna()
    dx=(wide[own+'_contrast'][2024]-wide[own+'_contrast'][2023]).to_numpy()
    dy=(wide.y[2024]-wide.y[2023]).to_numpy()
    corr=spearmanr(dx,dy).statistic
    rhos=[]
    for _ in range(2000):
        ix=rng.integers(0,len(dx),len(dx));r=spearmanr(dx[ix],dy[ix]).statistic
        if np.isfinite(r):rhos.append(r)
    lo,hi=np.quantile(rhos,[.025,.975])
    changes.append([g,len(dx),corr,lo,hi])
pd.DataFrame(changes,columns=['group','paired_plots','spearman','bootstrap_lo','bootstrap_hi']).to_csv(P/'swiss_year_change.csv',index=False)
# Existing Italian order-specific paired observations. Candidates unchanged from parent DB, no imputed trait values.
t=pd.read_csv(R/'analysis/trait_interaction_resource_v1/bat_features.csv.gz').set_index('accepted_key')
b=pd.read_csv(R/'analysis/measured_resource_heights_v1/paired_bat_passes.csv');b['bat']=b.key.replace({'eptesicus_serotinus':'cnephaeus_serotinus'})
b=b[b.exact&b.n.gt(0)].merge(t[B+['genus']],left_on='bat',right_index=True)
o=pd.read_csv(R/'analysis/measured_resource_heights_v1/plot_order_counts.csv').set_index(['Plot','Stratum'])
local=[]
for rr in b.to_dict('records'):
    u=o.loc[(rr['Plot'],'canopy')];l=o.loc[(rr['Plot'],'ground')]
    assert u.n_traps==l.n_traps
    up=u[ORD].to_numpy(float);lo=l[ORD].to_numpy(float)
    rr['y']=rr['canopy']/rr['n'];rr['openness']=u['Clear_canopy_%']-l['Clear_canopy_%'];rr['total']=contrast(up.sum(),lo.sum())
    for order,U,L0 in zip(ORD,up,lo):
        rr['c_'+order]=contrast(U,L0)-rr['total']
    local.append(rr)
I=pd.DataFrame(local);I.to_csv(P/'italy_features.csv',index=False)
pred=[]
for cohort,minplots,ac in [('full',1,AC),('stable',3,AC),('peak_only',1,AC[:1]),('peak_same_support',1,AC[:1]),('stable_peak',3,AC[:1])]:
    traits=['mass_g']+W+ac
    D=I[I.positive_plots.ge(minplots)].dropna(subset=traits).copy()
    if cohort in ['peak_same_support','stable_peak']:D=D.dropna(subset=AC)
    base=traits+['openness','total'];rich=base+ORDER
    models={'direct_structure_total':(base,[]),'order_composition':(rich,[]),'acoustic_x_prey':(rich,[(x,y) for x in ac for y in ORDER]),'wing_x_prey':(rich,[(x,y) for x in W for y in ORDER]),'joint_x_prey':(rich,[(x,y) for x in W+ac for y in ORDER])}
    for (plot,genus),te in D.groupby(['Plot','genus']):
        tr=D[D.Plot.ne(plot)&D.genus.ne(genus)]
        assert tr.bat.nunique()>=2 and not set(tr.bat)&set(te.bat)
        for lam in [.1,.5,2.]:
            for m,(f,interactions) in models.items():
                pp=fit(tr,te,f,lam,interactions,'bat')
                for rr,p in zip(te.itertuples(),pp):pred.append([cohort,lam,rr.Plot,rr.bat,rr.genus,rr.n,rr.y,m,p,logloss(rr.y,p),tr.bat.nunique()])
Q=pd.DataFrame(pred,columns=['cohort','ridge','plot','bat','genus','passes','y','model','p','loss','train_bats'])
Q.to_csv(P/'italy_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
T=Q.groupby(['cohort','ridge','model','bat']).agg(loss=('loss','mean'),units=('plot','size'),passes=('passes','sum')).reset_index()
T.to_csv(P/'italy_species_scores.csv',index=False)
F=T.groupby(['cohort','ridge','model']).agg(loss=('loss','mean'),species=('bat','size'),rows=('units','sum'),passes=('passes','sum')).reset_index()
F.to_csv(P/'italy_scores.csv',index=False)
print('Swiss source',len(d),'night x group pairs',len(d)//2,'plot-year group pairs',len(L),'positive',len(X),'unique plots',L['plot'].nunique(),'unique plot-year',len(L[['plot','year']].drop_duplicates()),'activity',int(d.n_active.sum()),'detector bins (groups not doubled)',int(d[d.group.eq('Ppipi')].total_bins.sum()))
print('Swiss plots held, ridge .5:');print(SW[(SW.split=='plot')&(SW.ridge==.5)].to_string(index=False))
print('Swiss years held, ridge .5:');print(SW[(SW.split=='year')&(SW.ridge==.5)].to_string(index=False))
print('Swiss year changes:');print(pd.read_csv(P/'swiss_year_change.csv').to_string(index=False))
print('Italy ridge .5:');print(F[F.ridge==.5].to_string(index=False))
