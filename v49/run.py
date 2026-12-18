from pathlib import Path
import sys
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import clean,raw,rate,pd,np,z
import sqlite3
db=sqlite3.connect(':memory:');db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
m=pd.read_sql("select taxon_key,source_field,numeric_value,source_flag from trait_source_values where match='exact_archive_key' and source_field in ('adult_mass_g','analysis_mass_g','Mass.g')",db)
d=raw[raw.panel_id.isin(clean.panel_id)&(raw.count_total>0)&(raw.binomial_archive_key==1)&(raw.paired_counts_known==1)]
H=pd.read_sql("select landscape_id,canopy_m from forest_environment_sources where source='forest'",db).set_index('landscape_id').canopy_m
db.close()
assert len(d)==442 and d.count_total.sum()==11918 and not d.duplicated(['panel_id','taxon_key']).any()
mass=m.query("source_flag=='False'").pivot(index='taxon_key',columns='source_field',values='numeric_value')
fruit=d.query("diet_complete==1 and det_fruit>=50").groupby('taxon_key').det_fruit.first().to_frame().join(mass)
fruit.to_csv(out/'traits.csv')
G='Guacharacal';A='artibeus_planirostris'
def data(small=25,big=35,field='analysis_mass_g',cut=5,omit='',metric='raw',extended=False):
    low=fruit.index[fruit[field]<=small]
    high=fruit.index[fruit[field]>=big]
    assert not set(low)&set(high)
    if metric=='onlyA':high=[A]
    if metric=='other':high=high.drop(A)
    h=d.copy()
    h['N']=h.count_total if metric!='balanced' else h.lower_count+h.upper_count/h.effort_ratio
    h['big']=h.N*h.taxon_key.isin(high)
    total=h.groupby('panel_id')[['big','N']].sum()
    f=h[h.taxon_key.isin(low)&(h.count_total>=cut)&(h.landscape_id!=omit)&(h.taxon_key!=omit)].copy()
    f['share']=10*total.big[f.panel_id].values/(total.N[f.panel_id].values-f.N.values)
    f['y']=rate(f.upper_count,f.count_total,f.effort_ratio)
    f['effort']=np.log(f.effort_ratio)
    f['short']=(25-f.landscape_id.map(H))/10
    f=f.dropna(subset=['share'] if extended else ['short','share'])
    assert f.share.between(0,10).all()
    g=f.groupby(['taxon_key','landscape_id'],as_index=False)[['share','short','y','effort']].mean()
    return g[g.groupby('taxon_key').y.transform('size')>=3].copy()
def fit(t,cols,te=None):
    S=pd.get_dummies(t.taxon_key,dtype=float)
    X=np.c_[S,t[cols]]
    w=1/np.sqrt(t.groupby('taxon_key').y.transform('size').values)
    B,_,rank,_=np.linalg.lstsq(X*w[:,None],t.y*w,rcond=None)
    assert rank==len(B)
    if te is None:return B[-2:]
    assert set(te.taxon_key)<=set(t.taxon_key)
    T=pd.get_dummies(te.taxon_key,dtype=float).reindex(columns=S.columns,fill_value=0)
    pred=np.c_[T,te[cols]]@B
    return np.mean(abs(te.y-pred.clip(0,100))),B[-2:],int(((pred<0)|(pred>100)).sum())
models={'main':{},'omitG':dict(omit=G),'omitS':dict(omit='sturnira_lilium'),'ten':dict(cut=10),'small20':dict(small=20),'big46':dict(big=46),'mass':dict(field='Mass.g'),'balanced':dict(metric='balanced'),'onlyA':dict(metric='onlyA'),'other':dict(metric='other'),'effort':{}}
fold=[];res=[];drops=[]
for k,args in models.items():
    t=data(**args)
    if k=='main':
        t.to_csv(out/'input.csv',index=False)
        print(t.groupby('taxon_key').y.size())
    z=['effort'] if k=='effort' else []
    both=z+['share','short']
    B=fit(t,both)
    errors=[];coeff=[]
    for name in sorted(t.landscape_id.unique()):
        tr=t[t.landscape_id!=name];te=t[t.landscape_id==name]
        assert name not in tr.landscape_id.values
        e=[];clips=[]
        for cols in [z,z+['share'],z+['short'],both]:
            err,b,clip=fit(tr,cols,te)
            e.append(err);clips.append(clip)
        errors.append(e);coeff.append(b)
        fold.append([k,name,len(te),*e,*b,*clips])
    if k=='main':
        for sp in sorted(t.taxon_key.unique()):drops.append([sp,*fit(t[t.taxon_key!=sp],both)])
    mae=np.mean(errors,axis=0)
    change=np.array(errors)[:,[2,1]]-np.array(errors)[:,3,None]
    res.append([k,t.landscape_id.nunique(),t.taxon_key.nunique(),len(t),*B,*np.min(coeff,axis=0),*np.max(coeff,axis=0),*mae,*change.mean(0),*(change>0).sum(0)])
def save(name,rows,cols):
    a=pd.DataFrame(rows,columns=cols.split());a.to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
    return a
r=save('summary',res,'model forests species n share short min_share min_short max_share max_short base share_only height_only both gain_share gain_short wins_share wins_short')
print(r.iloc[:,:16].round(2).to_string(index=False))
save('folds',fold,'model forest n base share_only height_only both share short clip_base clip_share clip_height clip_both')
save('drop',drops,'species share short')
# Separate A. planirostris from all other large frugivores.
def combined(extended):
    a=data(metric='onlyA',extended=extended).rename(columns={'share':'A'})
    b=data(metric='other',extended=extended).rename(columns={'share':'others'})
    j=a.merge(b[['taxon_key','landscape_id','others']],on=['taxon_key','landscape_id'],validate='1:1')
    assert np.allclose(j.A+j.others,data(extended=extended).share)
    return j
more=[];hold=[]
for ext in [False,True]:
    t=combined(ext)
    z=[] if ext else ['short']
    for tag,drop in [('full',[]),('noG',[G]),('noGG',[G,'Guaribas_SEMA3'])]:
        u=t[~t.landscape_id.isin(drop)]
        u=u[u.groupby('taxon_key').y.transform('size')>=3]
        cols=z+['others','A']
        B=fit(u,cols)
        errs=[];bs=[]
        for name in sorted(u.landscape_id.unique()):
            tr=u[u.landscape_id!=name];te=u[u.landscape_id==name]
            e0=fit(tr,z+['others'],te)[0]
            e1,b,_=fit(tr,cols,te)
            errs.append(e0-e1);bs.append(b[-1])
            hold.append([ext,tag,name,len(te),e0,e1,e0-e1,b[-1]])
        more.append([ext,tag,u.landscape_id.nunique(),u.taxon_key.nunique(),len(u),*B,min(bs),max(bs),np.mean(errs),sum(v>0 for v in errs)])
    if ext:t.to_csv(out/'expanded.csv',index=False,float_format='%.10g')
save('heldout',hold,'extended subset forest n before after gain slope')
print(save('separate',more,'extended subset forests species n others A min_A max_A gain wins').round(3).to_string(index=False))
t=combined(True)
mask=t.landscape_id.isin([G,'Guaribas_SEMA3'])
tr=t[~mask];test=t[mask].copy()
for name,cols in [('base',[]),('without_A',['others']),('both',['others','A'])]:
    S=pd.get_dummies(tr.taxon_key,dtype=float)
    w=1/np.sqrt(tr.groupby('taxon_key').y.transform('size').values)
    b=np.linalg.lstsq(np.c_[S,tr[cols]]*w[:,None],tr.y*w,rcond=None)[0]
    T=pd.get_dummies(test.taxon_key,dtype=float).reindex(columns=S.columns,fill_value=0)
    test[name]=(np.c_[T,test[cols]]@b).clip(0,100)
    assert np.isclose(abs(test.y-test[name]).mean(),fit(tr,cols,test)[0])
test.to_csv(out/'double.csv',index=False,float_format='%.10g')
print(abs(test[['base','without_A','both']].sub(test.y,axis=0)).groupby(test.landscape_id).mean())
# Verify fixed-effect coefficients by centering within species.
u=data()
v=u[['share','short','y']]
zv=(v-v.groupby(u.taxon_key).transform('mean')).values/np.sqrt(u.groupby('taxon_key').y.transform('size').values[:,None])
assert np.allclose(np.linalg.lstsq(zv[:,:2],zv[:,2],rcond=None)[0],r.loc[0,['share','short']].values.astype(float))
assert len(test)==5 and not set(test.landscape_id)&set(tr.landscape_id)
