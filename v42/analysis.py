"""Matched species pools, then separate tests using realized strata. Run from the package."""
import os, math
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
os.chdir(Path(__file__).resolve().parent)
D=Path('data');R=Path('results');R.mkdir(exist_ok=True)
B=99999
def save(df,name):
    pd.DataFrame(df).to_csv(R/(name+'.csv'),index=False,float_format='%.14g')
def inputs():
    x=pd.read_csv(D/'capture.csv').query('use').copy()
    d=pd.read_csv(D/'digits.csv').query("source_flag=='ok'").copy()
    d['d']=np.log(d.LD3/d.LD5)
    assert 'artibeus_lituratus' not in set(d.sp)
    a=pd.read_csv(D/'pair_decisions_v09.csv')
    a=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=1").copy()
    a=a.rename(columns=dict(panel_id='panel',landscape_id='forest',lower_count='L',upper_count='U',effort_ratio='r',taxon_key='sp',det_fruit='fruit',plant_diet_fraction='plant'))
    a=a[a.forest.isin(x.forest)].copy()
    ix=['forest','panel','sp']
    assert not a.duplicated(ix).any() and len(a)==415 and set(a.panel)==set(x.panel)
    for k in ['U','L','r','fruit','plant']:
        assert np.allclose(a[a.count_total>=5].set_index(ix).sort_index()[k],x.set_index(ix).sort_index()[k],equal_nan=True)
    assert not (a.groupby('sp')[['plant','fruit','det_inv']].nunique(dropna=False)>1).any().any()
    a=a[ix+['genus','U','L','r','fruit','plant','det_inv','archive_zero_unverified']].merge(d[['sp','d','n']],on='sp',how='left',validate='m:1')
    a['N']=a.U+a.L;a['y']=a.U/(a.U+a.r*a.L)
    a['guild']=np.select([a.fruit>=50,a.plant<=.2],['fruit','animal'],'other')
    u=a[a.N>=5].copy()
    assert len(u)==238 and u.N.sum()==9019 and u.d.notna().sum()==139 and u.sp.nunique()==82
    # Percentile rank sensitivity. Ties count half, all species including missing traits are competitors.
    g=u.groupby('panel').y
    u['rank0']=(g.rank(method='average')-1)/(g.transform('size')-1)
    a=a.merge(u[ix+['rank0']],how='left',on=ix)
    co=pd.concat([pd.read_csv(D/('locations_'+s+'.csv')) for s in ['archive','supplement']]).set_index('landscape_id').sort_index()
    assert set(co.index)==set(a.forest)
    l,m=np.deg2rad(co[['lat','lon']].values.T)
    h=np.sin((l[:,None]-l)*.5)**2+np.cos(l)*np.cos(l[:,None])*np.sin((m[:,None]-m)*.5)**2
    dist=pd.DataFrame(12742*np.arcsin(np.sqrt(h)),index=co.index,columns=co.index)
    save(dist.reset_index(),'km')
    return a,dist
def cohort(a,tag):
    z=a.copy()
    z=z[z.N>=(1 if tag=='n1' else 10 if tag=='n10' else 5)]
    if tag!='vertical_all': z=z[z.d.notna()]
    if tag=='spec2':z=z[z.n>=2]
    if tag=='strict_diet':
        z=z[(z.fruit>=80)|(z.det_inv>=80)]
    if tag=='zero':z=z[z.archive_zero_unverified==0]
    if tag=='no_Madre':z=z[z.forest!='Madre_Selva']
    if tag=='no_single':z=z[z.groupby('sp').forest.transform('nunique')>=2]
    if tag=='no_blood':z=z[z.sp!='desmodus_rotundus']
    z=z[z.guild!='other'].copy()
    z=z.groupby(['forest','guild','sp'],as_index=False).agg(
        y=('y','mean'),rank0=('rank0','mean'),N=('N','sum'),n=('n','first'),d=('d','first'),n_panel=('panel','size'))
    return z
def mpd(values,S,nearest=False):
    x=np.sort(np.asarray(values)[S],axis=1)
    n=S.shape[1]
    if nearest:
        dx=np.diff(x,axis=1)
        return (dx[:,0]+dx[:,-1]+np.minimum(dx[:,:-1],dx[:,1:]).sum(axis=1))/n
    return (x@(2*np.arange(n)-n+1))*2/(n*(n-1))
def test_cell(nm,forest,guild,members,prob,obs,values,rng):
    assert np.isclose(prob.sum(),1) and (prob>0).all() and np.isfinite(values).all()
    exp=prob@values
    truth=values[obs];sd=np.sqrt(prob@((values-exp)**2))
    ids=rng.choice(len(prob),B,p=prob)
    flat=dict(scenario=nm,forest=forest,guild=guild,observed_species='|'.join(members),n=len(members),combinations=len(prob),p_observed_set=prob[obs])
    for i,key in enumerate(['d','q']):
        flat.update({key+'_obs':truth[i],key+'_null':exp[i],key+'_diff':truth[i]-exp[i],key+'_sd':sd[i],key+'_p_high':prob[values[:,i]>=truth[i]-1e-12].sum()})
    return flat,values[ids]
def combine(cells,group='pooled',only_q=False):
    valid=[(c,z) for c,z in cells if c['guild']==group or group=='pooled']
    if not valid:return [],[]
    t=pd.DataFrame([c for c,_ in valid]);nm=t.scenario.iloc[0]
    fs=t.groupby('forest',as_index=False)[['d_obs','d_null','q_obs','q_null']].mean()
    fs['d_diff']=fs.d_obs-fs.d_null;fs['q_diff']=fs.q_obs-fs.q_null
    fs['scenario']=nm;fs['group']=group
    sim=np.zeros((B,2))
    for c,z in valid:sim+=z/((t.forest==c['forest']).sum()*len(fs))
    stats=[]
    for i,key in enumerate(['d','q']):
        if only_q and i==0:continue
        obs=fs[key+'_obs'].mean();exp=fs[key+'_null'].mean();v=sim[:,i]
        wt=fs[key+'_diff'];delta=obs-exp
        lo,hi=np.quantile(v,[.025,.975])
        ss=v.std(ddof=1)
        if ss>0:assert abs(v.mean()-exp)<7*ss/np.sqrt(B)+1e-10
        rows=dict(scenario=nm,group=group,axis=key,forests=len(fs),cells=len(t),species=len(set('|'.join(t.observed_species).split('|'))),
            species_cells=int(t.n.sum()),observed=obs,expected=exp,difference=delta,relative=delta/exp if exp>0 else np.nan,
            sd=ss,q025=lo,q975=hi,higher=int((wt>1e-12).sum()),both_higher=int(((fs.d_diff>1e-12)&(fs.q_diff>1e-12)).sum()) if not only_q else np.nan,
            p_high=(1+(v>=obs-1e-12).sum())/(1+B),p_low=(1+(v<=obs+1e-12).sum())/(1+B))
        if len(fs)>1:
            loo=(wt.sum()-wt)/(len(fs)-1)
            rows.update(min_omit=loo.min(),max_omit=loo.max())
        stats.append(rows)
    if not only_q:
        for r in stats:r['p_both_high']=max(u['p_high'] for u in stats)
    else:fs[['d_obs','d_null','d_diff']]=np.nan
    return stats,fs.to_dict('records')
def regional(a,dist):
    details=[];inv=[];res=[];sites=[];pool_detail=[];comb=[];omit=[]
    scenarios=['main','uniform','r1000','r2500','all','no_single','two_donors','spec2','n10','n1','strict_diet','no_blood','rank','nearest','no_Madre','zero','vertical_all']
    for ntag,tag in enumerate(scenarios):
        rng=np.random.default_rng(261218+ntag)
        z=cohort(a,tag);cells=[]
        if tag=='main':save(z,'joint_cohort')
        radius={'r1000':1000,'r2500':2500,'all':21000}.get(tag,1500)
        for f in sorted(z.forest.unique()):
            other=dist.loc[f];other=other[(other<=radius)&(other>0)].index
            for guild in ['fruit','animal']:
                t=z[z.guild==guild]
                focal=t[t.forest==f].set_index('sp')
                u=t[t.forest.isin(other)]
                assert f not in set(u.forest)
                pool=u.groupby('sp').agg(d=('d','first'),y=('y','mean'),rank0=('rank0','mean'),freq=('forest','nunique'),donors=('forest',lambda v:'|'.join(sorted(v))))
                if tag=='two_donors':pool=pool[pool.freq>=2]
                ids=np.flatnonzero(pool.index.isin(focal.index));k=len(ids);N=len(pool)
                reason='ok' if N>k>=2 else 'fewer_than_two' if k<2 else 'all_candidates_present'
                inv.append(dict(scenario=tag,forest=f,guild=guild,available=len(focal),n=k,pool=N,reason=reason,
                                excluded='|'.join(sorted(set(focal.index)-set(pool.index)))))
                if tag=='main':
                    for s,row in pool.iterrows():
                        pool_detail.append(dict(forest=f,guild=guild,sp=s,observed=int(s in focal.index),include_cell=reason=='ok',
                         measured_q=focal.at[s,'y'] if s in focal.index else np.nan,**row.to_dict()))
                if reason!='ok':continue
                sets=np.array(list(combinations(range(N),k)),dtype=int)
                w=pool.freq.to_numpy(dtype=float)[sets].prod(axis=1)
                p=w/w.sum() if tag!='uniform' else np.full(len(w),1/len(w))
                obs=np.flatnonzero((sets==ids).all(1)).item()
                v=np.column_stack([mpd(pool.d.fillna(0),sets,tag=='nearest'),mpd(pool.rank0 if tag=='rank' else pool.y,sets,tag=='nearest')])
                c,d=test_cell(tag,f,guild,list(pool.index[ids]),p,obs,v,rng)
                c['pool']=N
                if tag=='vertical_all':
                    for key in list(c):
                        if key.startswith('d_'):c[key]=np.nan
                details.append(c);cells.append((c,d))
                if tag=='main':
                    for j,sel in enumerate(sets):
                        comb.append(dict(forest=f,guild=guild,members='|'.join(pool.index[sel]),observed=int(j==obs),probability=p[j],d=v[j,0],q=v[j,1]))
        for g in ['pooled','fruit','animal']:
            r,per=combine(cells,g,tag=='vertical_all');res+=r;sites+=per
        print(tag,[(r['axis'],r['forests'],round(r['difference'],5),round(r['p_high'],4)) for r in res if r['scenario']==tag and r['group']=='pooled'])
    for name,t in [('regional',res),('forest',sites),('cells',details),('coverage',inv),('candidate_species',pool_detail),('subsets',comb)]:save(t,name)
if __name__=='__main__':
    a,km=inputs()
    regional(a,km)
