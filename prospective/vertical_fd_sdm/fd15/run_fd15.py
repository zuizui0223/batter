"""FD15: source-backed, partially identified period mapping. No calibrated resource/height model."""
import argparse, csv, hashlib, io, itertools, json, re, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl

P=Path(__file__).resolve().parent
HZIP='8533ee77a012c210054bad6d4566d5d626a9a7de515db501da7f597037a5e077'
PINS={'Bat_Diet_Data.xlsx':'68eeab33ff0de0198364ede5c012e6366ac63b0279858fb42261195bf068686d','Environmental_Insect.xlsx':'da86ae413d342cf8400ac7109584aa5034b285e02de2a53a10a672bfa88e3932'}
HOST={'A':'Myotis fimbriatus','B':'Myotis pilosus','C':'Myotis pequinius','D':'Hypsugo alaschanicus','E':'Rhinolophus ferrumequinum','F':'Myotis fimbriatus','G':'Myotis pilosus','H':'Myotis pequinius','I':'Hypsugo alaschanicus','J':'Rhinolophus ferrumequinum'}
sha=lambda b:hashlib.sha256(b).hexdigest()

def load(path):
    b=path.read_bytes();assert sha(b)==HZIP
    z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
    receipt=json.loads(z.read('receipt.json'));assert len(receipt['records'])==2
    out=[];schemas=[]
    for fn,h in PINS.items():
        raw=z.read(fn);assert sha(raw)==h
        pin=next(r for r in receipt['records'] if r['name']==fn);assert pin['catalog_sha256']==h and pin['bytes']==len(raw)
        w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
        for sh in w:
            rows=list(sh.values);diet=fn.startswith('Bat');hi=1 if diet else 0
            hdr=rows[hi];assert hdr[:9]==('Phylum','Class','Order','Family','Genus','Species','Similarity (%)','Classification level','bold/ncbi')
            cols=[i for i,x in enumerate(hdr) if isinstance(x,str) and re.fullmatch('[A-J][0-9]+',x)]
            assert len(set(hdr[i] for i in cols))==len(cols)
            # Explicit source legend in trailing columns, not a guessed mapping.
            if diet:
                last=max(cols);legend={r[last+2]:r[last+3] for r in rows[hi+1:] if r[last+2] is not None}
                assert legend=={k:v for k,v in HOST.items() if k in set(hdr[i][0] for i in cols)}
            current=None;periods={}
            if diet:
                for j,x in enumerate(rows[0]):
                    if isinstance(x,str) and re.fullmatch('Period [123]',x):current=int(x[-1])
                    if j in cols:assert current in [1,2,3];periods[j]=current
            values=rows[hi+1:];assert all(r[0]=='Arthropoda' and isinstance(r[2],str) and r[2] for r in values)
            m=np.array([[r[i] for i in cols] for r in values]);assert m.dtype.kind in 'iu' and (m>=0).all()
            meta=pd.DataFrame([r[:9] for r in values],columns=hdr[:9]);schemas.append({'workbook':fn,'sheet':sh.title,'taxon_rows':len(values),'sample_columns':len(cols),'matrix_values':m.size,'missing':0,'reads':int(m.sum()),'zero_all':int((m.sum(0)==0).sum()),'order_labels':sorted(set(meta.Order))})
            for k,i in enumerate(cols):
                sample=hdr[i];pre=sample[0];group=str(periods[i]) if diet else pre;species=legend[pre] if diet else ''
                for scope in ('insecta','arthropoda'):
                    mask=(meta.Class=='Insecta').to_numpy() if scope=='insecta' else np.ones(len(meta),bool)
                    v=m[:,k];sel=mask&(v>0);orders=meta.loc[sel,'Order'].to_numpy();reads=v[sel]
                    if not len(orders):
                        out.append(dict(source='diet' if diet else 'env',context=group,species=species,sample=sample,scope=scope,method='zero_positive',order='',fraction=np.nan,reads=0));continue
                    u,idx=np.unique(orders,return_inverse=True)
                    for method,weight in [('presence',np.ones(len(u))),('row_incidence',np.bincount(idx)),('reads',np.bincount(idx,weights=reads))]:
                        p=weight/weight.sum()
                        for order,f in zip(u,p):out.append(dict(source='diet' if diet else 'env',context=group,species=species,sample=sample,scope=scope,method=method,order=order,fraction=float(f),reads=int(reads.sum())))
    return pd.DataFrame(out),schemas

def H2(x,y):return float(0.5*np.sum((np.sqrt(x)-np.sqrt(y))**2))
def TV(x,y):return float(0.5*np.abs(x-y).sum())
def correct(p,delta,m=1):
    y=np.maximum(0,np.sqrt(p)+m*delta)**2
    return (y/y.sum(),False) if y.sum()>0 else (p.copy(),True)
def scores(data):
    scores=[];pooled=[];align=[];support=[];profiles=[];folds=[];checks=0
    for (scope,method),g in data[data.method!='zero_positive'].groupby(['scope','method']):
        q=g.pivot(index=['source','context','species','sample'],columns='order',values='fraction').fillna(0);assert np.max(abs(q.sum(1)-1))<1e-12;checks+=len(q)
        names=sorted(q.xs('diet',level='source').index.get_level_values('species').unique());orders=q.columns.tolist()
        d=q.xs('diet',level='source');e=q.xs('env',level='source');dgroups=d.groupby(level=['context','species']);ds=dgroups.mean();eg=e.groupby(level='context').mean()
        assert set(ds.index.get_level_values(0))=={'1','2','3'} and set(eg.index)=={'A','B','C'}
        for (t,s),n in dgroups.size().items():support.append({'scope':scope,'method':method,'source':'diet','context':t,'species':s,'n':int(n)})
        for t,n in e.groupby(level='context').size().items():support.append({'scope':scope,'method':method,'source':'env','context':t,'species':'','n':int(n)})
        assert len(names)==5 and len(ds)==15 and dgroups.size().min()>=5
        D=np.stack([ds.loc[str(t)].loc[names].to_numpy() for t in range(1,4)]) # period,species,order
        V=np.stack([eg.loc[k].to_numpy() for k in 'ABC']);W=d.groupby(level='context').mean().loc[['1','2','3']].to_numpy()
        for t in range(3):
            for si,s in enumerate(names):
                for k,order in enumerate(orders):profiles.append({'scope':scope,'method':method,'source':'diet','context':str(t+1),'species':s,'order':order,'fraction':D[t,si,k]})
            for k,order in enumerate(orders):profiles.append({'scope':scope,'method':method,'source':'env','context':'ABC'[t],'species':'','order':order,'fraction':V[t,k]})
        # Explicit period mapping is unknown. Exhaust ALL bijections, no optimization.
        for perm in itertools.permutations(range(3)):
            mapping=''.join('ABC'[i] for i in perm);E=V[list(perm)]
            for t in range(3):
                train=[i for i in range(3) if i!=t];assert t not in train;checks+=1
                S=D[train].mean(0);N=S.mean(0);delta=np.sqrt(E[t])-np.sqrt(E[train]).mean(0)
                residual=np.sqrt(D[t])-np.sqrt(S)
                # Direction of shared observed diet shift; not a statistical inference.
                common=residual.mean(0);den=np.linalg.norm(common)*np.linalg.norm(delta)
                align.append({'scope':scope,'method':method,'mapping':mapping,'period':t+1,'cosine':float(common@delta/den) if den>0 else np.nan})
                for j,s in enumerate(names):
                    sen=residual[[i for i in range(len(names)) if i!=j]].mean(0)
                    em,ef=correct(S[j],delta);eh,ehf=correct(S[j],delta,.5);cm,cf=correct(S[j],sen);ch,chf=correct(S[j],sen,.5)
                    models={'N':N,'S':S[j],'M':(N+S[j])/2,'R':E[t],'B':(S[j]+E[t])/2,'E':em,'E_half':eh,'C':cm,'C_half':ch}
                    for model,pr in models.items():
                        y=D[t,j];assert np.isclose(pr.sum(),1) and (pr>=0).all();h=H2(y,pr);tv=TV(y,pr);alt=1-float(np.dot(np.sqrt(y),np.sqrt(pr)));assert abs(h-alt)<2e-15;checks+=2
                        scores.append(dict(scope=scope,method=method,mapping=mapping,period=t+1,species=s,model=model,H2=h,TV=tv,train_periods=';'.join(str(i+1) for i in train),fallback={'E':ef,'E_half':ehf,'C':cf,'C_half':chf}.get(model,False)))
                        for k,o in enumerate(orders):folds.append(dict(scope=scope,method=method,mapping=mapping,period=t+1,species=s,model=model,order=o,pred=float(pr[k]),obs=float(y[k])))
                for weighting,P0 in [('equal_species',D.mean(1)),('equal_sample',W)]:
                    p=P0[t];n=P0[train].mean(0);r=E[t];delt=(np.sqrt(P0[train])-np.sqrt(E[train])).mean(0)
                    c,_=correct(r,delt);ch,_=correct(r,delt,.5)
                    for model,pr in {'N':n,'R':r,'H':(n+r)/2,'C':c,'C_half':ch}.items():
                        h=H2(p,pr);assert abs(h-(1-np.sqrt(p*pr).sum()))<2e-15;checks+=1
                        pooled.append(dict(scope=scope,method=method,mapping=mapping,weighting=weighting,period=t+1,model=model,H2=h,TV=TV(p,pr),diet_env_H=float(np.sqrt(H2(p,r)))))
    s=pd.DataFrame(scores);p=pd.DataFrame(pooled);a=pd.DataFrame(align);f=pd.DataFrame(folds)
    # Equal species within period and equal periods (complete matched support).
    sm=s.groupby(['scope','method','mapping','model'],as_index=False)[['H2','TV']].mean();pm=p.groupby(['scope','method','mapping','weighting','model'],as_index=False)[['H2','TV','diet_env_H']].mean()
    return s,p,a,pd.DataFrame(support),pd.DataFrame(profiles),f,sm,pm,checks

def main():
    parser=argparse.ArgumentParser();parser.add_argument('archive',type=Path);parser.add_argument('--output',type=Path,default=P/'results');args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    data,schema=load(args.archive);s,p,a,support,profiles,folds,sm,pm,checks=scores(data)
    for name,t in [('species_scores',s),('pooled_scores',p),('alignment',a),('support',support),('profiles',profiles),('predictions',folds),('species_summary',sm),('pooled_summary',pm)]:t.to_csv(args.output/(name+'.csv'),index=False)
    z={'status':'SOURCE_ACQUIRED_HOST_KEY_VERIFIED_ENV_PERIOD_KEY_MISSING','source_sha256':HZIP,'source_workbooks_sha256':PINS,'schema':schema,'host_names':sorted(set(HOST.values())),'primary_env_match':'STOP','numeric_checks':checks,'species_forecast_rows':len(s),'pooled_forecast_rows':len(p),'permutations':6,'ecological_gate':False,'limits':['environment A/B/C no verified period key','no trap effort, exact place/date or height','DNA detections not abundance or selection','only three periods, not independent validation']}
    (args.output/'receipt.json').write_text(json.dumps(z,indent=2)+'\n');print(json.dumps(z,indent=2))
    print('\nSPECIES PRIMARY');print(sm.query("scope=='insecta' and method=='presence'").pivot(index='mapping',columns='model',values='H2').round(6).to_string())
    print('\nPOOLED PRIMARY');print(pm.query("scope=='insecta' and method=='presence' and weighting=='equal_species'").pivot(index='mapping',columns='model',values='H2').round(6).to_string())
    print('\nALIGNMENT');print(a.query("scope=='insecta' and method=='presence'").groupby('mapping').cosine.mean().to_string())
if __name__=='__main__':main()
