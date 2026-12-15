from pathlib import Path
import io,zipfile,base64,json,numpy as np,pandas as pd
o=Path(__file__).resolve().parent
p=o.parent/'prospective'
q=p/'macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer'
z=p/'bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
a=pd.read_csv(zipfile.ZipFile(io.BytesIO(base64.b64decode(z.read_bytes()))).open('pair_decisions_v09.csv'))
d=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5").copy()
d=d[~d.landscape_id.isin(['Pinkaiti','Catuaba','Tolima','PedrasGrandes'])].copy()
d['y']=100*d.upper_count/(d.upper_count+d.lower_count*d.effort_ratio)
d['raw']=100*d.upper_count/d.count_total
can=pd.read_csv(q/'sdm_forest_inputs.csv').set_index('forest').canopy
j=pd.DataFrame(json.loads((q/'wing_convergence/gedi_profile_results.json').read_text())['sites']).set_index('forest')
F=j[['centroid','low_0_10']].copy()
profiles=np.array(j.profile.to_list())
H=np.sqrt(profiles/profiles.sum(1,keepdims=True))
assert np.allclose(H,np.array(j.hellinger.to_list()))
F=pd.concat([F,pd.DataFrame(H,index=j.index).add_prefix('h'),can],axis=1)
fields=['canopy','centroid','low_0_10']
rows=[];species=[];scores=[];validation=[]
def fit(X,y,key,pen):
    xx=X.copy();yy=y.copy()
    for k in np.unique(key):
        m=key==k;xx[m]-=X[m].mean(0);yy[m]-=y[m].mean()
    return np.linalg.solve(xx.T@xx+pen*np.eye(X.shape[1]),xx.T@yy)
for label in ['main','n10','noRio','raw','wide','noParacou']:
    data=d[d.count_total>=(10 if label=='n10' else 5)]
    b=data.groupby(['landscape_id','taxon_key'])[['y','raw']].mean().reset_index()
    b=b[b.landscape_id.isin(F.dropna(subset=['canopy'] if label=='wide' else fields).index)]
    if label in ['noRio','noParacou']:b=b[b.landscape_id!=('RioDoce' if label=='noRio' else 'Paracou')]
    b=b[b.groupby('taxon_key').y.transform('size')>=3].reset_index(drop=True)
    f=b.landscape_id.values;s=b.taxon_key.values;y=b['raw' if label=='raw' else 'y'].values
    b.to_csv(o/('records_'+label+'.csv'),index=False)
    for name in (['canopy'] if label=='wide' else fields+['profile']):
        features=[name] if name!='profile' else [c for c in F if c.startswith('h')]
        X=F.loc[f,features].to_numpy()
        if len(features)==1:
            slope=fit(X,y,s,0)[0]
            deletes=[fit(X[f!=g],y[f!=g],s[f!=g],0)[0] for g in np.unique(f)]
            for k in np.unique(s):
                m=s==k;v=X[m,0]
                species.append([label,name,k,sum(m),np.polyfit(v,y[m],1)[0]])
            rows.append([label,name,len(b),len(set(s)),len(set(f)),slope,min(deletes),max(deletes)])
        forest_scores=[]
        for g in np.unique(f):
            train=f!=g
            tr=F.loc[np.unique(f[train]),features].to_numpy()
            Z=(X-tr.mean(0))/np.sqrt(np.mean(np.sum((tr-tr.mean(0))**2,axis=1)))
            common=fit(Z[train],y[train],s[train],3 if name=='profile' else 0)
            err=[]
            for i in np.flatnonzero(~train):
                m=train&(s==s[i]);assert m.sum()>=2
                mu=y[m].mean();dx=Z[i]-Z[m].mean(0)
                dev=fit(Z[m],y[m]-Z[m]@common,s[m],3)
                pred=np.clip([mu,mu+dx@common,mu+dx@(common+dev)],0,100)
                err.append(abs(pred-y[i]))
                if label=='main':validation.append([name,g,s[i],y[i],*pred])
            mae=np.mean(err,axis=0);forest_scores.append(mae)
            scores.append([label,name,g,len(err),*mae])
        z=np.array(forest_scores)
        if label=='main':print(name,len(b),len(set(s)),len(z),z.mean(0).round(3),(z[:,0,None]>z[:,1:]).sum(0))
for file,arr,cols in [('slopes',rows,'scenario feature rows species forests beta min_delete max_delete'),('species',species,'scenario feature taxon forests beta'),('scores',scores,'scenario feature forest n baseline common varying'),('validation',validation,'feature forest taxon observed baseline common varying')]:
    pd.DataFrame(arr,columns=cols.split()).to_csv(o/(file+'.csv'),index=False)
r=pd.read_csv(o/'scores.csv')
u=r.groupby(['scenario','feature'])[['baseline','common','varying']].mean()
u.to_csv(o/'summary.csv');print((u.baseline-u.common).unstack().round(2))
