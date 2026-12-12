"""Order-free trajectory orientation, frozen matched-code design."""
from pathlib import Path
import hashlib,itertools,json,re
import numpy as np
import pandas as pd
OUT=Path('solar_direction_output');OUT.mkdir(exist_ok=True)
R={'status':'START','limits':['Public archive counts differ from final paper. Exact original point mask not independently reproduced.','Site pairing inferred only from exact date and site tokens, not confirmed by Appendix S1.','Trajectory spread is not time-ordered heading; acoustic detection and prey confounding remain.','Z relative to microphone, not ground or panel height.']}
def save():
    (OUT/'receipt.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
    print('SOLAR_DIRECTION '+json.dumps(R,allow_nan=False),flush=True)
def metric(q,minn,rms,weight=False,angle=False):
    x=q[['x (m)','y (m)']].to_numpy(float)
    if len(np.unique(x,axis=0))<minn:return None
    if weight:
        w=1/q.Imprecision.to_numpy(float)**2;w/=w.sum()
    else:w=np.ones(len(x))/len(x)
    v=x-w@x
    C=(v*w[:,None]).T@v
    total=np.trace(C)
    if total<rms**2:return None
    a=float((C[0,0]-C[1,1])/total)
    if angle:
        contrast=float(np.hypot(C[0,0]-C[1,1],2*C[0,1])/total)
        if contrast<.3:return None
        a/=contrast
    assert abs(a)<=1+1e-10
    return float(np.clip(a,-1,1))
def summarize(t):
    rows=[]
    for (farm,pair,taxon),q in t.groupby(['farm','pair','taxon'],sort=True):
        c=q[q.arm=='C'];s=q[q.arm=='T']
        if min(len(c),len(s))<3:continue
        rows.append(dict(farm=farm,pair=pair,taxon=taxon,nC=len(c),nT=len(s),C=float(c.A.mean()),T=float(s.A.mean()),difference=float(s.A.mean()-c.A.mean())))
    n=pd.DataFrame(rows)
    if n.empty:return {'matched_taxon_pairs':0,'pairs':0,'farms':0,'screen':False,'mean_difference':None}
    p=n.groupby(['farm','pair'],as_index=False).difference.mean()
    f=p.groupby('farm').difference.mean()
    vals=f.to_numpy(float)
    mean=float(vals.mean())
    loo=float(((vals.sum()-vals)/(len(vals)-1)).min()) if len(vals)>1 else None
    perm=[abs(float(np.mean(vals*np.array(s)))) for s in itertools.product([-1,1],repeat=len(vals))]
    return {'matched_taxon_pairs':len(n),'pairs':len(p),'farms':len(f),'nC':int(n.nC.sum()),'nT':int(n.nT.sum()),'positive_farms':int((vals>0).sum()),'mean_difference':mean,'min_leave_farm':loo,'screen':bool(len(p)>=6 and len(f)>=5 and mean>0 and (vals>0).sum()>len(vals)/2 and loo is not None and loo>0),'descriptive_two_sided_sign_flip_p':float(np.mean(np.array(perm)>=abs(mean)-1e-12)),'farm_results':[{'farm':str(k),'difference':float(v)} for k,v in f.items()],'pair_results':p.to_dict('records'),'matched_cells':rows,'taxon_diagnostic':n.groupby('taxon').difference.agg(['size','mean']).reset_index().to_dict('records')}
try:
    p=Path('prior/solar.csv')
    with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='5425b39d4c36184567ec22b38a871ee27a7cf02834e021de4da82f6d0f065cdf'
    d=pd.read_csv(p,sep=';',low_memory=False)
    assert len(d)==15346 and d.id_site.nunique()==29
    for k in ['x (m)','y (m)','z (m)','Imprecision']:
        d[k]=pd.to_numeric(d[k].astype(str).str.replace(',','.',regex=False),errors='raise')
        assert np.isfinite(d[k]).all()
    assert (d.Imprecision>0).all()
    def parse(s):
        m=re.fullmatch(r'(\d{8})_([A-Za-z]+\d+)_([CT])([A-Za-z]+\d+)_(control|traitement|traitment)',s)
        assert m is not None,s
        date,token,arm,repeat,tag=m.groups()
        assert token==repeat and (arm=='C')==(tag=='control')
        farm=re.sub(r'\d+$','',token)
        return date,token,arm,farm
    maps={s:parse(s) for s in d.id_site.unique()}
    d[['date_code','token','arm','farm']]=pd.DataFrame([maps[s] for s in d.id_site],index=d.index)
    assert d.arm.eq(d.typeSite).all()
    assert d.date.str.replace(':','',regex=False).eq(d.date_code).all()
    d['pair']=d.date_code+'_'+d.token
    d['farm']=d.date_code+'_'+d.farm
    complete=d.groupby('pair').arm.nunique()
    pairs=complete[complete==2].index
    assert len(pairs)==12
    R['raw_pairs']=len(pairs)
    R['unmatched_site_codes']=int(d.loc[~d.pair.isin(pairs),'id_site'].nunique())
    q=d[d.pair.isin(pairs)].copy()
    key=['id_site','typeSite','date','Trajectory_identifier']
    R['candidate_trajectories']=q.groupby(key).ngroups
    for label,minn,rms,weight,angle in [('primary',5,1,False,False),('strict',10,2,False,False),('precision_weighted',5,1,True,False),('axis_angle',5,1,False,True)]:
        tracks=[]
        for _,t in q.groupby(key,sort=False):
            assert t.Species_corrected.nunique()==t.guild.nunique()==1
            g=t.iloc[0]
            if g.guild not in ['SRE','MRE','LRE']:continue
            a=metric(t,minn,rms,weight,angle)
            if a is None:continue
            z=float(t['z (m)'].median())
            tracks.append({'farm':g.farm,'pair':g.pair,'arm':g.arm,'taxon':g.Species_corrected,'guild':g.guild,'A':a,'z_band':'low' if z<=2 else ('mid' if z<=5 else 'high')})
        t=pd.DataFrame(tracks)
        assert not t.empty
        s=summarize(t);s['eligible_trajectories']=len(t)
        if label=='primary':
            s['relative_z_bands']={k:summarize(t[t.z_band==k]) for k in ['low','mid','high']}
        R.setdefault('analyses',{})[label]=s;save()
    R['status']='ANALYSIS_COMPLETE';save()
except Exception as e:
    R.update(status='SOURCE_OR_QC_STOP',error_type=type(e).__name__,error=str(e)[:500]);save();raise
