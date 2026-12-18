from pathlib import Path
import numpy as np
import pandas as pd
p=Path(__file__).resolve().parent
t=pd.read_csv(p.parent/'joined.csv').set_index('key')
a=pd.read_csv(p.parents[1]/'traits/data.csv')
e='Epomops buettikoferi'
h='Hypsignathus monstrosus'
x=pd.DataFrame(index=t.index,columns=['loading','AR','ratio'],dtype=float)
m=pd.read_csv(p/'measurements.csv').set_index('taxon')
x['ratio']=m[['MC3','P1_3','P2_3']].sum(axis=1,min_count=3)/m[['MC5','P1_5','P2_5']].sum(axis=1,min_count=3)
x['loading']=m.loading_N_m2
x['AR']=m.AR
b=m.loc[h]
assert abs(b.span_m**2/b.area_m2-b.AR)<.1 and abs(b.mass_kg*9.81/b.area_m2-b.loading_N_m2)<.2
assert np.isclose(x.loc[e,'ratio'],188/143)
assert np.isclose(x.loc['Nanonycteris veldkampi','ratio'],1.375)
assert np.isclose(x.loc[h,'ratio'],449/329.5)
proxy='Myonycteris torquata'
legacy=x.loc[proxy,'ratio']
x.loc[proxy,'ratio']=np.nan
x.join(t[['k','upper','lower','share']]).to_csv(p/'coverage.csv',float_format='%.9g')
pred=[]
for subset in ['lower','all']:
 for key in x.columns:
    train=(a if subset=='all' else a[a.k>0]).dropna(subset=[key])
    u=np.log(train[key].values)
    for sp,val in x[key].dropna().items():
        if subset=='lower' and not t.loc[sp,'k']:continue
        for out in ['upper','lower','share']:
            w=train[out].values
            slope=(u-u.mean())@w/np.sum((u-u.mean())**2)
            y=w.mean()+slope*(np.log(val)-u.mean())
            obs=t.loc[sp,out]
            pred.append([subset,sp,key,out,val,len(u),train[key].min(),train[key].max(),not train[key].min()<=val<=train[key].max(),obs,w.mean(),y,abs(w.mean()-obs),abs(y-obs)])
pd.DataFrame(pred,columns='subset taxon trait outcome value training_n min max extrapolation observed baseline predicted error_mean error_trait'.split()).to_csv(p/'transfer.csv',index=False,float_format='%.8g')
from itertools import permutations
rows=[]
for source,ev,nv in [('primary',188/143,93.5/68),('Andersen',(66.5+68+42+42.5+57+57.5)/(65+66+31+31.5+31+32.5),91/66.5),('Lagos',(66.5+68+42+42.5+57+57.5)/(65+66+31+31.5+31+32.5),83.5/62)]:
    for include in [False,True]:
        for subset in ['lower','all']:
            test=x.ratio.copy()
            test.loc[e]=ev
            test.loc['Nanonycteris veldkampi']=nv
            if include:test.loc[proxy]=legacy
            test=test.dropna()
            if subset=='lower':test=test[t.loc[test.index,'k']>0]
            train=a.dropna(subset=['ratio'])
            if subset=='lower':train=train[train.k>0]
            z=np.log(train.ratio.values);v=np.log(test.values)
            for out in ['upper','lower','share']:
                w=train[out].values;y=t.loc[test.index,out].values
                base=w.mean()
                fit=base+(v-z.mean())*((z-z.mean())@w)/np.sum((z-z.mean())**2)
                rm=lambda pred:np.mean((pred-y)**2)**.5
                prob=np.mean([rm(np.array(f))<=rm(fit)+1e-9 for f in permutations(fit)])
                rows.append([source,include,subset,out,len(test),rm(base),rm(fit),prob])
pd.DataFrame(rows,columns='source include_leptodon subset outcome n baseline rmse p_label'.split()).to_csv(p/'sensitivity.csv',index=False,float_format='%.8g')
