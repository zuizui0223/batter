from pathlib import Path
import sys,itertools,hashlib
import pandas as pd
import numpy as np
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parents[1]/'v29'))
from samples import raw,amana
s=pd.read_csv(p/'sources.csv').set_index('key')
if len(sys.argv)>1:
    import rdata
    f=Path(sys.argv[1])
    assert hashlib.sha1(b'blob '+str(f.stat().st_size).encode()+b'\0'+f.read_bytes()).hexdigest()=='f388070e3be1cec60ff4e5606ae89d6635165598'
    e=rdata.read_rda(f)['elton_mammals'].set_index('MSW3_ID')
    for k,r in s.iterrows():
        x=e.loc[r.MSW3_ID]
        assert x.Genus+' '+x.Species==k+('i' if k.startswith('Nanonycteris') else '')
        assert (x['Diet.Fruit'],x['Diet.Nect'],x['Diet.Certainty'])==(r.fruit,r.nectar,r.certainty)
t=pd.read_csv(p.parent/'rates/species.csv').query("site=='Tai' and cut==5").set_index('key')
assert set(t.index)==set(s.index)
t=s.join(t[['k','U0','L0','U1','L1']])
t['upper']=100*(t.U1/1800.75-t.U0/1080)
t['lower']=100*(t.L1/1201.25-t.L0/972)
t['share']=100*(t.U1/(t.U1+t.L1*1800.75/1201.25)-t.U0/(t.U0+t.L0*1080/972))
t['logRR']=np.log((t.U1/1800.75)/(t.U0/1080))
t.to_csv(p/'joined.csv',float_format='%.9g')
a=pd.read_csv(p.parent/'traits/data.csv',index_col=0).query('k>0').copy()
a['forearm']=raw.groupby('taxon_key').FL.first()
rows=[];pred=[]
def run(label,d,key,yname,mode):
    x=np.log(d.forearm.values) if key=='forearm' else d.fruit.values
    y=d[yname].values
    if not np.ptp(x):return
    group=np.array([i.split()[0] if mode=='genus' else i for i in d.index])
    mean=np.zeros(len(d));fit=mean.copy()
    for v in np.unique(group):
        i=group==v
        if mode=='transfer':
            train=a.dropna(subset=[key])
            u=np.log(train.forearm.values) if key=='forearm' else train.fruit.values
            w=train[yname].values
        else:u=x[~i];w=y[~i]
        mean[i]=w.mean()
        slope=(u-u.mean())@w/np.sum((u-u.mean())**2) if np.ptp(u) else 0
        fit[i]=mean[i]+slope*(x[i]-u.mean())
    rm=lambda z:np.mean((z-y)**2)**.5
    r=np.corrcoef(x,y)[0,1]
    perm=np.array(list(itertools.permutations(x-x.mean())))@(y-y.mean())
    prob=np.mean(abs(perm)>=abs((x-x.mean())@(y-y.mean()))-1e-10)
    rows.append([label,key,yname,mode,len(d),r,prob,rm(mean),rm(fit),100*(1-rm(fit)/rm(mean))])
    pred.extend(zip([yname]*len(d),[label]*len(d),[key]*len(d),[mode]*len(d),d.index,y,mean,fit))
lo=t[t.k>0]
assert len(lo)==4
for label,d in [('lower4',lo),('all6',t),('all_no_H',t.drop('Hypsignathus monstrosus')),('no_D2',lo.query("certainty=='ABC'")),('no_H',lo.drop('Hypsignathus monstrosus')),('no_N',t.drop('Nanonycteris veldkampi')),('legacy_strict',t.drop(['Scotonycteris zenkeri','Myonycteris torquata','Nanonycteris veldkampi']))]:
 for key in ['forearm','fruit']:
    for y in ['upper','lower','share','logRR']:
        for mode in ['species','genus','transfer']:
            if mode=='transfer' and (y=='logRR' or label=='no_N'):continue
            run(label,d,key,y,mode)
for name,data,cols in [('summary',rows,'subset trait response model n r p_abs baseline rmse gain_pct'),('predictions',pred,'response subset trait model species obs mean prediction')]:
    pd.DataFrame(data,columns=cols.split()).to_csv(p/(name+'.csv'),index=False,float_format='%.8g')
