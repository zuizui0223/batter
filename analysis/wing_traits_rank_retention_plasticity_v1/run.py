"""Observed rank retention vs relative niche displacement in repeated dyads."""
from pathlib import Path
import itertools,numpy as np,pandas as pd
from scipy.stats import t
O=Path(__file__).resolve().parent;R=O.parents[1]
P=pd.read_csv(R/'analysis/wing_geometry_gedi_spacing_v1/pairs.csv.gz')
E=pd.concat([pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment.csv'),pd.read_csv(R/'analysis/acoustic_gedi_expansion_v1/environment_new.csv')],ignore_index=True)
S=pd.read_csv(R/'analysis/gedi_layer_gap_v1/environment_scale.csv',index_col=0);metrics=['upper30','upper','lower','pgap','trough'];E[metrics]=(E[metrics]-S.loc[metrics,'mean'])/S.loc[metrics,'sd']
F=['finger','ar','wl','mass','peak','band'];C=[c+'_abs' for c in F];G=['fruit','aerial','animal_glean','nectar','omnivore','flutter','trawl','blood']
A=C+['fa_abs','ar_crane_abs','wl_crane_abs']
coverage=[];effects=[];nested=[];descriptive=[];cohort=[]
def transitions(h,support=None,near=1e-12,n=10,exclude=()):
    h=h[h.n.ge(n)&~h.forest.isin(exclude)].dropna(subset=C).copy()
    by=['method','guild','family','pair','a','b','forest']
    # Equal panel means for each pair/forest; no cross-forest panel matching claimed.
    agg=h.groupby(by,as_index=False).agg(gap=('signed_gap','mean'),**{c:(c,'first') for c in A},shared_food=('shared_food','first'),congeneric=('congeneric','first'),panels=('block','nunique'))
    if support:
        e=E[E.eligible&E.support.eq(support)].set_index('forest');assert not e.index.duplicated().any()
        agg=agg.join(e[metrics],on='forest',how='inner')
    agg=agg[agg.gap.abs()>near]
    out=[]
    for _,g in agg.groupby(['method','guild','family','pair']):
        for x,y in itertools.combinations(g.sort_values('forest').itertuples(),2):
            assert x.forest!=y.forest
            v=dict(method=x.method,guild=x.guild,family=x.family,pair=x.pair,a=x.a,b=x.b,f1=x.forest,f2=y.forest,block=x.forest+'|'+y.forest+'|'+x.guild+'|'+x.family,gap1=x.gap,gap2=y.gap,rank=float(np.sign(x.gap)==np.sign(y.gap)),move=abs(y.gap-x.gap),spacing=abs(abs(y.gap)-abs(x.gap)),mean_gap=(abs(x.gap)+abs(y.gap))/2,shared_food=x.shared_food,congeneric=x.congeneric,**{c:getattr(x,c) for c in A})
            if support:
                for c in metrics:v[c]=abs(getattr(x,c)-getattr(y,c))
            out.append(v)
    cols=['method','guild','family','pair','a','b','f1','f2','block','gap1','gap2','rank','move','spacing','mean_gap','shared_food','congeneric']+A+(metrics if support else [])
    return pd.DataFrame(out,columns=cols)
def prep(h,terms,y):
    q=h.dropna(subset=terms+[y]).copy()
    q=q[q.groupby('block').pair.transform('nunique')>=2]
    return q.reset_index(drop=True)
def ids(q):return sorted(set(q.f1)|set(q.f2)),sorted(set(q.a)|set(q.b)),sorted(q.pair.unique())
def design(q,terms,y):
    if not len(q):return None
    w=1/np.sqrt(q.groupby('pair').pair.transform('size').to_numpy(float))
    v=q[terms+[y]];w2=pd.Series(w**2,index=q.index);z=v-v.mul(w2,axis=0).groupby(q.block).transform('sum').div(w2.groupby(q.block).transform('sum'),axis=0)
    X=z[terms].to_numpy(float)*w[:,None];Y=z[y].to_numpy(float)*w
    if len(q)-q.block.nunique()-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
    b=np.linalg.lstsq(X,Y,rcond=None)[0]
    return b,X,Y
def stats(q):
    if not len(q):return {}
    w=1/q.groupby('pair').pair.transform('size');result={'rank_equal_dyad':np.average(q['rank'],weights=w),'rank_raw':q['rank'].mean(),'retained':int(q['rank'].sum()),'reversed':int((1-q['rank']).sum())}
    for k in ['move','spacing']:
        result[k+'_equal_dyad']=np.average(q[k],weights=w)
        for r in [0,1]:
            h=q[q['rank']==r];result[k+'_rank'+str(r)]=h[k].mean() if len(h) else np.nan
    return result
def analyze(h,method,guild,sample,y,envs=(),cs=C,extra=(),primary=False,detail=False):
    h=h.copy();terms=cs.copy()+list(extra)
    for e in envs:
        for c in cs:
            k=c+'@'+e;h[k]=h[c]*h[e];terms.append(k)
    q=prep(h,terms,y);fs,sp,ps=ids(q);nf,ns,npair=map(len,(fs,sp,ps))
    row=dict(method=method,guild=guild,sample=sample,outcome=y,env='+'.join(envs) or 'none',model='+'.join(cs)+('+'+'+'.join(extra) if extra else ''),primary=primary,raw_rows=len(h),rows=len(q),forests=nf,species=ns,pairs=npair,blocks=q.block.nunique(),fit=False,complete_deletions=False);coverage.append(row)
    if y=='rank' and sample in ['all','GEDI','near_tie','n20']:descriptive.append(dict(**row,**stats(q)))
    if nf<3 or ns<10 or npair<10:return
    v=design(q,terms,y)
    if v is None:return
    b,X,Y=v;row['fit']=True;ss=Y@Y;loss=((Y-X@b)**2).sum()
    if detail:
        target=[terms.index(c+'@'+envs[0] if envs else c) for c in C]
        z={}
        for name,j in [('bone',[0]),('wing',[1,2]),('acoustic',[4,5])]+[(c,[i]) for i,c in enumerate(F)]:
            drop={target[i] for i in j};A0=X[:,[i for i in range(len(terms)) if i not in drop]];l=((Y-A0@np.linalg.lstsq(A0,Y,rcond=None)[0])**2).sum();z['partial_'+name]=1-loss/l
        nested.append(dict(**row,R2=1-loss/ss,**z))
        for v in q.itertuples():cohort.append(dict(method=method,guild=guild,sample=sample,outcome=y,pair=v.pair,f1=v.f1,f2=v.f2,rank=v.rank,move=v.move,spacing=v.spacing))
    ses=[];ranges=[]
    for axis,keys in [('forest',fs),('species',sp),('pair',ps)]:
        V=[]
        for k in keys:
            mask=(q.f1!=k)&(q.f2!=k) if axis=='forest' else (q.a!=k)&(q.b!=k) if axis=='species' else q.pair!=k
            zz=prep(q[mask],terms,y);r=design(zz,terms,y)
            if r is not None:V.append(r[0])
        if len(V)==len(keys) and len(V)>=3:
            V=np.array(V);ses.append(np.sqrt((len(V)-1)/len(V)*((V-V.mean(0))**2).sum(0)));ranges.append([V.min(0),V.max(0)])
        else:ses.append(np.full(len(b),np.nan));ranges.append([np.full(len(b),np.nan)]*2)
    row['complete_deletions']=bool(np.isfinite(ses).all());se=np.maximum.reduce(ses);df=min(nf,ns,npair)-1
    for i,c in enumerate(terms):
        ci=t.ppf(.975,df)*se[i];pv=2*t.sf(abs(b[i]/se[i]),df) if np.isfinite(se[i]) and se[i]>0 else np.nan
        effects.append(dict(**row,term=c,beta=b[i],lo=b[i]-ci,hi=b[i]+ci,p=pv,forest_delete_min=ranges[0][0][i],forest_delete_max=ranges[0][1][i],species_delete_min=ranges[1][0][i],species_delete_max=ranges[1][1][i],pair_delete_min=ranges[2][0][i],pair_delete_max=ranges[2][1][i],R2=1-loss/ss))
base=transitions(P);gedi=transitions(P,'primary')
base.to_csv(O/'transitions_all.csv',index=False);gedi.to_csv(O/'transitions_GEDI.csv',index=False)
for m in ['capture','acoustic']:
    fg='fruit' if m=='capture' else 'aerial'
    for g in ['pooled']+G:
        def subset(h):return h[h.method.eq(m)&(True if g=='pooled' else h.guild.eq(g))]
        h=subset(base);z=subset(gedi)
        analyze(h,m,g,'all','rank',primary=g==fg,detail=g in [fg,'pooled'])
        analyze(h,m,g,'all','move',detail=g in [fg,'pooled'])
        analyze(z,m,g,'GEDI','rank',detail=g in [fg,'pooled'])
        analyze(z,m,g,'GEDI','move',['upper30'],primary=g==fg,detail=g in [fg,'pooled'])
        if g not in [fg,'pooled']:continue
        analyze(z,m,g,'GEDI','move',detail=True)
        analyze(h,m,g,'gap_adjusted','rank',extra=['mean_gap'])
        for lab,opts in [('near_tie',dict(near=.05)),('n20',dict(n=20)),('no_BDFFP',dict(exclude=('BDFFP',)))]:
            analyze(subset(transitions(P,**opts)),m,g,lab,'rank')
            analyze(subset(transitions(P,'primary',**opts)),m,g,lab,'move',['upper30'])
        for lab,filtercol in [('shared_food','shared_food'),('same_genus','congeneric')]:
            analyze(h[h[filtercol]],m,g,lab,'rank')
            analyze(z[z[filtercol]],m,g,lab,'move',['upper30'])
        for lab,hh,y,envs in [('forearm',h,'rank',()),('forearm',z,'move',['upper30'])]:
            analyze(hh,m,g,lab,y,envs,cs=C+['fa_abs'])
        for ee in [['upper'],['lower'],['pgap'],['upper30','lower']]:
            analyze(z,m,g,'environment_sensitivity','move',ee)
        analyze(subset(transitions(P,'near')),m,g,'near_support','move',['upper'])
        for hh,y,ee in [(h,'rank',()),(z,'move',['upper30'])]:
            vv=hh.dropna(subset=['ar_crane_abs','wl_crane_abs'])
            analyze(vv,m,g,'crane_canonical',y,ee)
            analyze(vv,m,g,'crane_paired',y,ee,cs=['finger_abs','ar_crane_abs','wl_crane_abs','mass_abs','peak_abs','band_abs'])
        print(m,g,'done',flush=True)
B=pd.DataFrame(effects);B['p_holm']=np.nan
sel=B.primary&B.term.str.split('@').str[0].isin([c for c in C if c!='mass_abs'])&((B.outcome=='rank')|B.term.str.endswith('@upper30'))&B.p.notna();ii=B.loc[sel].sort_values('p').index
B.loc[ii,'p_holm']=np.minimum(1,np.maximum.accumulate(B.loc[ii,'p'].to_numpy()*np.arange(20,20-len(ii),-1)))
pd.DataFrame(coverage).to_csv(O/'coverage.csv',index=False);B.to_csv(O/'effects.csv',index=False);pd.DataFrame(nested).to_csv(O/'nested.csv',index=False);pd.DataFrame(descriptive).to_csv(O/'descriptive.csv',index=False);pd.DataFrame(cohort).to_csv(O/'cohorts.csv',index=False)
print(pd.DataFrame(coverage).query('primary').to_string(index=False));print(B[B.primary][['method','guild','outcome','term','beta','lo','hi','p','p_holm']].to_string(index=False))
