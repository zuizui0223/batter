"""Taxonomic prediction sensitivity; never empirical trait completion."""
from pathlib import Path
import numpy as np,pandas as pd
O=Path(__file__).resolve().parent; P=O.parent/'niche_three_traits_v1/run.py'
s=P.read_text().split('cov=[];eff=[];cv=[];ecov=[];ee=[];ecv=[]')[0]
s=s.replace("O=Path(__file__).resolve().parent; R=O.parents[1]; DB=R/'database/tables'","O=Path(__file__).resolve().parent; R=O.parents[1]; DB=R/'database/tables'; O=Path(TARGET); O.mkdir(exist_ok=True)")
s=s.replace("O.parent/","(R/'analysis')/")
s=s.replace("M=U[F].dropna().mean();SD=U[F].dropna().std();U[F]=(U[F]-M)/SD","U=np.log(pd.read_csv(TRAITS,index_col=0)); scale=pd.read_csv(R/'analysis/niche_three_traits_v1/scaling.csv',index_col=0); M=scale.mean_log; SD=scale.sd_log; U[F]=(U[F]-M)/SD; U.loc[S.family.reindex(U.index).eq('Pteropodidae'),['peak','band']]=np.nan")
g=dict(__file__=str(P),TARGET=str(O/'prediction_work'),TRAITS=str(O/'direct_traits.csv'))
exec(compile(s,str(P),'exec'),g)
U=g['U']; F=g['F']; I=g['I']; prune=g['prune'];fit=g['fit'];envfit=g['envfit'];env=g['env'];a=g['a'];d=g['d'];S=g['S']
Q=U.loc[U.family.ne('Pteropodidae')].copy()
rng=np.random.default_rng(20261226);pred=[];cal=[];resid={}
# Estimate genus mean shrunk to family mean (prior weight 3), no outcome or other focal traits.
# Held-genus calibration uses family prediction only; uncertainty intentionally conservative for known genera.
for c in F[:3]:
    tr=Q.dropna(subset=[c]);err=[]
    for genus,h in tr.groupby('genus'):
        t=tr[tr.genus!=genus]
        for row in h.itertuples():
            f=t[t.family==row.family][c]
            if len(f)>=3:err.append([row.Index,c,getattr(row,c),f.mean(),row.family])
    E=pd.DataFrame(err,columns=['key','trait','actual','predicted','family']); E['error']=E.actual-E.predicted;cal.append(E)
    for k,row in Q[Q[c].isna()].iterrows():
        f=tr[tr.family==row.family][c];h=tr[tr.genus==row.genus][c]
        if len(f)<3:continue
        mu=(h.sum()+3*f.mean())/(len(h)+3)
        er=E.loc[E.family==row.family,'error'].to_numpy()
        if len(er)<10:er=E.error.to_numpy()
        if len(er)<10:continue
        resid[(k,c)]=er-er.mean()
        pred.append([k,c,mu,float(np.sqrt(np.mean(er**2))),len(h),len(f),row.family])
V=pd.DataFrame(pred,columns=['key','trait','predicted_z','held_genus_rmse_z','genus_n','family_n','family'])
V.to_csv(O/'predicted_traits.csv',index=False);pd.concat(cal).to_csv(O/'imputation_calibration.csv',index=False)
records=[];cover=[]
sets={'binary_capture':a[a.method=='capture'],'binary_acoustic':a[a.method=='acoustic'],'multi_capture_all':d[d.method=='capture'],'multi_acoustic_all':d[d.method=='acoustic']}
for draw in range(100):
    Z=Q.copy()
    for v in V.itertuples():
        Z.loc[v.key,v.trait]=v.predicted_z+rng.choice(resid[v.key,v.trait])
    for sample,h0 in sets.items():
        h0=h0.drop(columns=F).join(Z[F],on='key')
        for y in (['center'] if sample.startswith('binary') else ['center','width','shape']):
            h=prune(h0,y)
            if h.forest.nunique()<4 or h.key.nunique()<12:continue
            if draw==0:cover.append([sample,y,len(h),h.forest.nunique(),h.key.nunique(),'trait'])
            b=fit(h,F,y)
            if b is not None:
                for c,val in zip(F,b):records.append([draw,sample,y,'trait',c,val])
            r=prune(h.merge(env,on='forest'),y,True,2)
            if r.forest.nunique()<5 or r.key.nunique()<12:continue
            for c,i in zip(F,I):r[i]=r[c]*r.upper30
            if draw==0:cover.append([sample,y,len(r),r.forest.nunique(),r.key.nunique(),'interaction'])
            v=envfit(r,y,I)
            if v is not None:
                for c,val in zip(I,v[0]):records.append([draw,sample,y,'interaction',c,val])
    if draw%20==0:print(draw,flush=True)
A=pd.DataFrame(records,columns=['draw','sample','outcome','model','term','beta'])
A.to_csv(O/'prediction_draw_effects.csv',index=False)
A.groupby(['sample','outcome','model','term']).beta.agg(draws='count',median='median',q025=lambda x:x.quantile(.025),q975=lambda x:x.quantile(.975)).to_csv(O/'prediction_sensitivity.csv')
pd.DataFrame(cover,columns=['sample','outcome','rows','forests','species','model']).to_csv(O/'prediction_coverage.csv',index=False)
