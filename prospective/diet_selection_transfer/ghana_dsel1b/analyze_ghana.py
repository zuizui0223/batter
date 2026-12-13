"""DSEL1B: source-specific fruit identity transfer. No causal selection estimate.
Protocol: batter analysis/diet-selection-transfer-20261214, commit 056e7e30443c958c57c46d84b2b24ee2db05aa92.
Usage: python analyze_ghana.py source.zip output_dir
"""
import sys, json, zipfile, hashlib, io, math
from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime, date
import numpy as np
import pandas as pd
import openpyxl

src=Path(sys.argv[1]); out=Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(src.read_bytes())=='8d9b5316985bf9da77db9523d52d61bb71886104f244f2c1163169e0a587b3b6'
with zipfile.ZipFile(src) as z:
    assert z.testzip() is None
    raw=z.read('Ghana.xlsx')
assert sha(raw)=='d30b4d5e48fd7fbb3ef8c01cd8f44102de1e7d960245ef4a677bb9ba78501b68'
w=openpyxl.load_workbook(io.BytesIO(raw),data_only=True)

def month(x):
    assert isinstance(x,(datetime,date)),repr(x)
    return pd.Period(x, freq='M')
def label(x):
    s=str(x).strip()
    return 'Ficus spp' if s=='Ficus spp.' else s

def num(x):
    assert isinstance(x,(float,int)) and math.isfinite(x) and x>=0,repr(x)
    return float(x)

fruit=list(w['Fruiting abundance'].values)
assert fruit[0][1]=='Mean fruiting abundance per tree'
plants=[label(x) for x in fruit[1][1:] if x is not None]
assert len(plants)==17 and len(set(plants))==17
mapped=['Ficus spp' if x.startswith('Ficus ') else x for x in plants]
assert mapped.count('Ficus spp')==5
categories=list(dict.fromkeys(mapped)); k=len(categories); assert k==13
ix={s:i for i,s in enumerate(categories)}
Araw=pd.DataFrame([[num(v) for v in r[1:1+len(plants)]] for r in fruit[2:] if r[0] is not None],index=[month(r[0]) for r in fruit[2:] if r[0] is not None],columns=plants).sort_index()
assert Araw.index.is_unique and len(Araw)==21

def collapse(a):
    return np.stack([a[:,[i for i,n in enumerate(mapped) if n==c]].sum(1) for c in categories],axis=1)
Acat=pd.DataFrame(collapse(Araw.values),index=Araw.index,columns=categories)
assert np.allclose(Acat.sum(axis=1),Araw.sum(axis=1))

# Capture row incidence, not independently verified animal IDs or amounts.
tr=defaultdict(Counter); trap_rows=Counter(); duplicate_items=0
for r in list(w['samples from Trapped bats'].values)[2:]:
    if r[0] is None:
        assert all(x is None for x in r)
        continue
    m=month(r[0]);assert r[1]=='Epomophorus gambianus'
    items=[label(s) for s in r[3:6] if s is not None]; duplicate_items+=len(items)-len(set(items))
    tr[m].update(set(items));trap_rows[m]+=1
# Roost reported item counts: missing cells interpreted as no reported record only in a positive-reporting month.
rr=list(w['Faecal & ejecta samples'].values)
ro_months=[month(x) for x in rr[1][1:] if x is not None]; assert len(ro_months)==len(set(ro_months))==21
ro=defaultdict(Counter)
for r in rr[2:]:
    if r[0] is None: assert all(x is None for x in r);continue
    c=label(r[0]); assert c not in {a for v in ro.values() for a in v}
    for m,v in zip(ro_months,r[1:]):
        if v is not None:
            v=num(v); assert v==int(v);ro[m][c]+=int(v)
streams={'trap':tr,'roost':ro}
coverage=[]; Dcounts={}
for stream, rows in streams.items():
    d=pd.DataFrame([[rows.get(m,{}).get(c,0) for c in categories] for m in Araw.index],index=Araw.index,columns=categories)
    Dcounts[stream]=d
    for m in Araw.index:
        r=rows.get(m,{}); matched=int(d.loc[m].sum()); total=sum(r.values());
        # coverage of all recorded items, not known fruit-only because some categories ambiguous.
        coverage.append(dict(stream=stream,month=str(m),source_reported_items=total,matched_fruit_incidence=matched,matched_fraction_all_items=(matched/total if total else None),unmatched_items=json.dumps({key:int(v) for key,v in r.items() if key not in ix},ensure_ascii=False,sort_keys=True),resource_proxy_total=float(Acat.loc[m].sum()),source_capture_rows=(int(trap_rows[m]) if stream=='trap' else None)))
    assert set(rows).issubset(set(Araw.index))
pd.DataFrame(coverage).to_csv(out/'coverage.tsv',sep='\t',index=False)
Acat.index.astype(str)
Acat.to_csv(out/'measured_fruit_proxy_by_month.tsv',sep='\t',index_label='month')
for s,d in Dcounts.items():d.to_csv(out/f'{s}_matched_fruit_incidence.tsv',sep='\t',index_label='month')

# All splits fixed by calendar, not by outcome. Mean of equal months, equal held blocks.
months=list(Araw.index)
blocks=[]
for y in sorted(set(m.year for m in months)):
    blocks.append(('year',str(y),[m for m in months if m.year==y],[m for m in months if m.year!=y]))
for y,q in sorted(set((m.year,m.quarter) for m in months)):
    beg=pd.Period(year=y,month=3*(q-1)+1,freq='M');end=beg+2
    blocks.append(('purged_quarter',f'{y}Q{q}',[m for m in months if beg<=m<=end],[m for m in months if m<beg-1 or m>end+1]))

checks=0;maxcheck=0.0

def ck(x):
    global checks,maxcheck
    x=abs(float(x));checks+=1;maxcheck=max(maxcheck,x);assert x<1e-9,x

def close(v):
    v=np.asarray(v,dtype=float);assert v.ndim==1 and np.all(np.isfinite(v)) and (v>=0).all() and v.sum()>0
    p=v/v.sum();ck(p.sum()-1);return p

def smooth(v,eps):return (1-eps)*close(v)+eps/k

def loss(p,q):
    h=1-float(np.sqrt(p*q).sum());h2=float(((np.sqrt(p)-np.sqrt(q))**2).sum()/2);ck(h-h2)
    tv=float(abs(p-q).sum()/2);assert h>=-1e-9 and h<=1+1e-9 and 0<=tv<=1+1e-9
    return max(0,h),tv

scores=[]; folds=[]; skips=[]
for s,dc in Dcounts.items():
    for minimum in [5,10,1]:
        eligible=[m for m in months if dc.loc[m].sum()>=minimum and Acat.loc[m].sum()>0]
        for kind,b,test,train in blocks:
            assert not set(test)&set(train)
            tr0=[m for m in train if m in eligible]; te0=[m for m in test if m in eligible]
            for scale in ['raw','train_mean','presence']:
                X=Araw.values.copy();zero_cols=[]
                if scale=='train_mean':
                    means=Araw.loc[train].values.mean(0) if train else np.zeros(len(plants));zero_cols=[p for p,v in zip(plants,means) if v<=0]
                    X=np.divide(X,means,out=np.zeros_like(X),where=means>0)
                X=collapse(X)
                if scale=='presence':X=(X>0).astype(float)
                Xi=pd.DataFrame(X,index=Araw.index,columns=categories)
                trm=[m for m in tr0 if Xi.loc[m].sum()>0];tem=[m for m in te0 if Xi.loc[m].sum()>0]
                if len(trm)<3 or not tem:
                    skips.append(dict(stream=s,minimum=minimum,split=kind,block=b,scale=scale,train=len(trm),test=len(tem),reason='insufficient support'));continue
                trD=np.stack([close(dc.loc[m].values) for m in trm]);trA=np.stack([close(Xi.loc[m].values) for m in trm])
                for eps in [.02,.01,.05]:
                    D=smooth(trD.mean(0),eps)
                    # geometric-mean ratio of smoothed observed composition to measured proxy composition, training contexts only
                    R=np.exp(np.mean(np.log((1-eps)*trD+eps/k)-np.log((1-eps)*trA+eps/k),axis=0))
                    assert np.isfinite(R).all() and (R>0).all()
                    folds.append(dict(stream=s,minimum=minimum,split=kind,block=b,scale=scale,eps=eps,train_months=';'.join(map(str,trm)),test_months=';'.join(map(str,tem)),zero_train_mean_plants=';'.join(zero_cols),n_train=len(trm),n_test=len(tem)))
                    for m in tem:
                        p=close(dc.loc[m].values); a=smooth(Xi.loc[m].values,eps)
                        pred={'U':np.ones(k)/k,'A':a,'D':D,'M':close((a+D)/2),'S':close(a*R)}
                        for mod,v in pred.items():
                            ck(v.sum()-1);h,tv=loss(p,v)
                            scores.append(dict(stream=s,minimum=minimum,split=kind,block=b,scale=scale,eps=eps,month=str(m),model=mod,H2=h,TV=tv,n_matched=int(dc.loc[m].sum()),observed=json.dumps(p.tolist()),predicted=json.dumps(v.tolist())))

sc=pd.DataFrame(scores);sc.to_csv(out/'held_predictions.tsv',sep='\t',index=False)
pd.DataFrame(folds).to_csv(out/'fold_support.tsv',sep='\t',index=False)
pd.DataFrame(skips).to_csv(out/'skipped_folds.tsv',sep='\t',index=False)
keys=['stream','minimum','split','scale','eps']
# Verify each scored month has all 5 models, same target support.
assert (sc.groupby(keys+['block','month']).model.nunique()==5).all()
assert not sc.duplicated(keys+['block','month','model']).any()
bm=sc.groupby(keys+['block','model'],as_index=False).agg(H2=('H2','mean'),TV=('TV','mean'),months=('month','nunique'))
bm.to_csv(out/'held_block_scores.tsv',sep='\t',index=False)
agg=bm.groupby(keys+['model'],as_index=False).agg(H2=('H2','mean'),TV=('TV','mean'),n_blocks=('block','nunique'),n_months=('months','sum'))
agg.to_csv(out/'summary_scores.tsv',sep='\t',index=False)
primary=agg.query('minimum==5 and scale=="raw" and eps==.02',engine='python').copy()
print('Primary (equal held blocks):')
print(primary.to_string(index=False))
print('\nPrimary year-specific:')
print(bm.query('minimum==5 and scale=="raw" and eps==.02 and split=="year"',engine='python').to_string(index=False))
# Independent formula and aggregation readback from stored rows for all saved scores.
check2=0;mx=0.
for r in sc.itertuples(index=False):
    p=np.array(json.loads(r.observed));v=np.array(json.loads(r.predicted))
    for diff in [r.H2-sum((math.sqrt(x)-math.sqrt(y))**2 for x,y in zip(p,v))/2,r.TV-sum(abs(x-y) for x,y in zip(p,v))/2]:
        check2+=1;mx=max(mx,abs(diff));assert abs(diff)<1e-9
for r in agg.itertuples(index=False):
    sub=bm[(bm.stream==r.stream)&(bm.minimum==r.minimum)&(bm.split==r.split)&(bm.scale==r.scale)&(bm.eps==r.eps)&(bm.model==r.model)]
    check2+=2;mx=max(mx,abs(r.H2-float(sub.H2.sum()/len(sub))),abs(r.TV-float(sub.TV.sum()/len(sub))))
    assert mx<1e-9
rece={
    'source_zip_sha256':sha(src.read_bytes()),'workbook_sha256':sha(raw),'months':list(map(str,months)), 'plants':plants,'categories':categories,'trap_source_rows':int(sum(trap_rows.values())),'deduplicated_items_removed':int(duplicate_items),
    'stream_totals':{s:{'reported_items':int(sum(sum(v.values()) for v in rows.values())),'matched_items':int(Dcounts[s].values.sum()),'months_positive_report':int(sum(sum(v.values())>0 for v in rows.values())),'months_at_least_5_matched':int((Dcounts[s].sum(axis=1)>=5).sum())} for s,rows in streams.items()},
    'scores':len(sc),'scored_folds':len(folds),'skipped_folds':len(skips),'numeric_checks':checks,'numeric_max_error':maxcheck,'readback_checks':check2,'readback_max_error':mx,
    'primary':primary.to_dict(orient='records'),'primary_year_blocks':bm.query('minimum==5 and scale=="raw" and eps==.02 and split=="year"',engine='python').to_dict(orient='records')}
(out/'result.json').write_text(json.dumps(rece,ensure_ascii=False,indent=2))
print('\nReceipt totals:',json.dumps({k:rece[k] for k in ['stream_totals','scores','scored_folds','skipped_folds','numeric_checks','numeric_max_error','readback_checks','readback_max_error']},indent=2))
