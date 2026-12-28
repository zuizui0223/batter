from pathlib import Path
import sys, re, hashlib
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
ROOT=Path(__file__).resolve().parents[2]
O=Path(__file__).resolve().parent
D=ROOT/'database/extensions/vertical_prey_structure_v1'
J=ROOT/'database/extensions/joint_height_structure_v1'
T=ROOT/'database/tables'
effects=[]
def fit(panel,d,y,x,cluster=None):
    cols=[y]+x+([cluster] if cluster else [])
    d=d[cols].dropna().copy()
    xx=d[x]; xx=(xx-xx.mean())/xx.std(ddof=0)
    X=np.column_stack([np.ones(len(d)),xx.to_numpy()])
    n,k=X.shape
    if n<len(x)+5 or not np.isfinite(X).all() or np.linalg.matrix_rank(X)<k: return
    bread=np.linalg.inv(X.T@X); yv=d[y].to_numpy(); beta=bread@X.T@yv
    resid=yv-X@beta
    if cluster:
        G=d[cluster].nunique()
        if G<5: return
        meat=np.zeros((k,k))
        for label in d[cluster].unique():
            ix=(d[cluster]==label).to_numpy()
            score=X[ix].T@resid[ix]; meat+=np.outer(score,score)
        cov=bread@meat@bread*(G/(G-1))*((n-1)/(n-k)); df=G-1
    else:
        G=n
        leverage=np.sum((X@bread)*X,axis=1)
        if np.any(leverage>=1-1e-10): return
        U=X*(resid/(1-leverage))[:,None]
        cov=bread@(U.T@U)@bread; df=n-k
    se=np.sqrt(np.diag(cov)); crit=student_t.ppf(.975,df)
    r2=1-np.sum(resid**2)/np.sum((yv-yv.mean())**2)
    for i,name in enumerate(x,1):
        effects.append(dict(panel=panel,outcome=y,predictor=name,n=n,clusters=G,beta=beta[i],lo=beta[i]-crit*se[i],hi=beta[i]+crit*se[i],p=2*student_t.sf(abs(beta[i]/se[i]),df),r2=r2))
def logratio(a,b,p=0): return np.log((a+p)/(b+p))
def wide(d,idx,layer,columns):
    w=d.pivot(index=idx,columns=layer,values=columns)
    w.columns=['_'.join(c) for c in w.columns]
    return w.reset_index()
s=pd.read_csv(sys.argv[1]); assert len(s)==66 and s.plot_id.nunique()==33
r=[]
for _,a in s.iterrows():
    for h in ['canopy','understorey']:
        row={k:a[k] for k in ['plot_id','year','CH_m','CH_sd','gap_prop']}
        for k in ['n_arthropod_1','n_arthropod_2','biomass_arthropod_1','biomass_arthropod_2','PAI_leafoff','PAI_leafon','rh_m','temp_m']:
            row[k]=a[k+'_'+h]
        row.update(layer=h,landscape_id='Laegern',source_doi='10.64898/2026.08.04.742465',prey_abundance=row['n_arthropod_1']+row['n_arthropod_2'],prey_biomass=row['biomass_arthropod_1']+row['biomass_arthropod_2'])
        r.append(row)
s=pd.DataFrame(r); s.to_csv(D/'laegern_prey_plot_year_layer.csv',index=False)
keys=['plot_id','year','layer']
j=s.merge(pd.read_csv(J/'structure_plot_year_layer.csv'),on=keys,validate='one_to_one')
assert len(j)==132 and np.allclose(j.PAI_leafoff_x,j.PAI_leafoff_y) and np.allclose(j.CH_m_x,j.CH_m_y)
b=s.merge(pd.read_csv(J/'species_plot_year_layer.csv'),on=keys,validate='one_to_one')
assert len(b)==132
w=wide(b,['plot_id','year'],'layer',['prey_abundance','prey_biomass','PAI_leafon','gap_prop','activity_index_sum','effort_bins','group_specific_prey_n'])
w['gap']=w.gap_prop_canopy
w['openness_proxy']=w.PAI_leafon_understorey-w.PAI_leafon_canopy
w['prey_ratio']=logratio(w.prey_abundance_canopy,w.prey_abundance_understorey)
w['biomass_ratio']=logratio(w.prey_biomass_canopy,w.prey_biomass_understorey)
w['bat_ratio']=logratio((w.activity_index_sum_canopy+.5)/w.effort_bins_canopy,(w.activity_index_sum_understorey+.5)/w.effort_bins_understorey)
w['group_prey_ratio']=logratio(w.group_specific_prey_n_canopy,w.group_specific_prey_n_understorey,.5)
w.to_csv(O/'laegern_pairs.csv',index=False)
x=['openness_proxy','gap','year']
for y in ['prey_ratio','biomass_ratio']: fit('Laegern:resource',w,y,x,'plot_id')
for prey in ['prey_ratio','biomass_ratio','group_prey_ratio']: fit('Laegern:P_pipistrellus',w,'bat_ratio',[prey]+x,'plot_id')
# Apennines
fs=pd.read_csv(T/'forest_structure.csv.gz'); fs=fs[fs.source.eq('doi:10.1016/j.foreco.2026.124382') & fs.variable.isin(['all_insect','diptera','moth','open_percent','trap_height_m'])].copy()
fs[['station','layer']]=fs.site.str.replace('Apennines ','',regex=False).str.rsplit(' ',n=1,expand=True)
a=fs.pivot(index=['station','layer'],columns='variable',values='value').reset_index()
a.to_csv(D/'apennines_existing_prey_structure.csv',index=False)
q=wide(a,['station'],'layer',['all_insect','moth','diptera','open_percent'])
q['openness']=q.open_percent_canopy-q.open_percent_ground
for k in ['all_insect','moth','diptera']: q[k+'_ratio']=logratio(q[k+'_canopy'],q[k+'_ground'],.5)
fit('Apennines:resource',q,'all_insect_ratio',['openness'])
lr=pd.read_csv(T/'layer_records.csv.gz',low_memory=False); lr=lr[lr.source_id.eq('A2:cistrone_plots')].copy()
traits=pd.read_csv(ROOT/'analysis/paired_vertical_horizontal_niche_v1/paired_endpoints.csv')
traits=traits[traits.forest.eq('Apennines')]; fields=['d3rel','d5rel','mass','peak','band']
coverage=[]
for name,g in lr.groupby('name_original'):
    t=g.accepted_key.dropna().unique(); strict=len(t)==1 and not bool(re.search(r'\bcf\b|\bsp\b|/|group|complex|spp',name,re.I))
    key=t[0] if len(t)==1 else ''
    h=wide(g,['station'],'layer',['count']).merge(q,on='station',validate='one_to_one')
    h['total']=h.count_canopy+h.count_ground
    h['bat_ratio']=logratio(h.count_canopy,h.count_ground,.5)
    active=h[h.total>0]
    tr=traits[traits.key.eq(key)]
    complete=len(tr)==1 and tr[fields].notna().all(axis=1).iloc[0]
    eligible=strict and h.total.sum()>=10 and len(active)>=8
    coverage.append(dict(name=name,key=key,strict=strict,total=h.total.sum(),active_plots=len(active),complete_traits=complete,response_eligible=eligible))
    if eligible:
        fit('Apennines:'+key,active,'bat_ratio',['all_insect_ratio','openness'])
        fit('Apennines:'+key,active,'bat_ratio',['moth_ratio','diptera_ratio','openness'])
pd.DataFrame(coverage).to_csv(O/'apennines_taxon_gate.csv',index=False)
# Brisbane
f=pd.ExcelFile(sys.argv[2])
bt=pd.read_excel(f,sheet_name='Beetle data').iloc[:,:5].rename(columns={'Obs':'trap','Abundance':'beetle_count','Richness':'richness','Edge.dist':'edge_m','Height':'layer'})
env=[]
for sheet in ['Ground level enviros','Canopy level enviros']:
    v=pd.read_excel(f,sheet_name=sheet); env.append(v.iloc[:,[0,4]].set_axis(['trap','canopy_cover_percent'],axis=1))
e=pd.concat(env); z=bt.merge(e,on='trap',how='left',validate='one_to_one'); z[['patch','position']]=z.trap.str.extract(r'^(S\d+)([GC])')
assert len(z)==80 and z.patch.nunique()==10
z['layer']=z.layer.str.lower(); z['cover_complement']=100-z.canopy_cover_percent
z['source_doi']='10.5061/dryad.14hp7'; z.to_csv(D/'brisbane_beetle_trap.csv',index=False)
v=wide(z,['patch','edge_m'],'layer',['beetle_count','cover_complement']).dropna()
v['beetle_ratio']=logratio(v.beetle_count_canopy,v.beetle_count_ground,.5)
v['cover_contrast']=v.cover_complement_canopy-v.cover_complement_ground
v['log_edge']=np.log(v.edge_m)
v.to_csv(O/'brisbane_pairs.csv',index=False)
fit('Brisbane:resource_only',v,'beetle_ratio',['cover_contrast','log_edge'],'patch')
pd.DataFrame(effects).to_csv(O/'effects.csv',index=False)
print('Laegern rows',len(s),'plots',s.plot_id.nunique(),'pairs',len(w),'complete leafon',w.openness_proxy.notna().sum())
print('Apennines pairs',len(q)); print(pd.DataFrame(coverage).to_string(index=False))
print('Brisbane rows',len(z),'cover nonmissing',z.canopy_cover_percent.notna().sum(),'complete pairs',len(v),'patches',v.patch.nunique())
print(pd.DataFrame(effects).round(4).to_string(index=False))
