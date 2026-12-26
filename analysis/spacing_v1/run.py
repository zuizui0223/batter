"""python3 run.py : trait spacing inside forests (A) and trait difference against range overlap (B). See PLAN.md"""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE); N=9999
DB='../../database/tables/'; S=pd.read_csv('../complete_v1/inputs/surveys.csv'); kk=K_.drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S['key']=S.taxon_key.map(kk).fillna(S.taxon_key); S.loc[S.bone_level>3,'bone']=np.nan; S=S[(S.landscape_id!='Greensboro')&~S.high_duty&~S.key.isin(HDS)]
FR=S[(S.family=='Phyllostomidae')&(S.guild=='fruit')&(S.method=='capture')]; IN=S[(S.family!='Phyllostomidae')&(S.invertebrate_diet.fillna(100)>=90)]
t=pd.read_csv(DB+'traits.csv.gz').set_index('accepted_key'); sp=pd.read_csv(DB+'species.csv.gz').set_index('accepted_key').family
def table(G):
    a=G.groupby('key').agg(finger=('bone','first'),low=('peak','first'),mass=('mass','first'),family=('family','first')); return a
def tree(keys): return np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in keys]))+1e-6*np.eye(len(keys))).T
def nulls(v,keys,seed=1,n=N):
    r=np.random.default_rng(seed); return v[np.array([r.permutation(len(v)) for _ in range(n)])], (lambda b:(b-b.mean(1,keepdims=True))/b.std(1,keepdims=True)*v.std()+v.mean())(r.standard_normal((n,len(v)))@tree(keys))
def P2(o,z): c=z.mean(); return (1+(np.abs(z-c)>=abs(o-c)-1e-12).sum())/(len(z)+1)
def nn(X): X=np.sort(X,-1); g=np.diff(X,axis=-1); inf=np.full(g.shape[:-1]+(1,),np.inf); return np.minimum(np.concatenate([inf,g],-1),np.concatenate([g,inf],-1)).mean(-1)
R=[]
def A(name,G,x,minn=5,drop=None,n=N):
    T_=table(G)[x].dropna(); keys=np.array(T_.index); ix=pd.Index(keys); L=[(f,ix.get_indexer(sorted(set(h.key)&set(keys)))) for f,h in G.groupby('landscape_id') if f!=drop]; L=[(f,i) for f,i in L if len(i)>=minn]
    use=np.unique(np.concatenate([i for _,i in L])); re=pd.Index(use); L=[(f,re.get_indexer(i)) for f,i in L]; keys=keys[use]; v=T_.values[use].astype(float); st=lambda V:np.mean([nn(V[:,i]) for _,i in L],0); o=st(v[None])[0]; s,b=nulls(v,keys,n=n); s,b=st(s),st(b)
    r=dict(test='A',group=name,trait=x,units=len(L),species=len(v),observed=o,expected=s.mean(),effect=(o-s.mean())/s.std(),p_shuffle=P2(o,s),p_tree=P2(o,b),effect_tree=(o-b.mean())/b.std()); R.append(r); return r
O=pd.read_csv(DB+'occurrences.csv.gz',usecols=['accepted_key','lat','lon'],low_memory=False).dropna(); O['cell']=np.floor(O.lat).astype(int)*1000+np.floor(O.lon).astype(int); cells=O.groupby('accepted_key').cell.agg(set)
OCC=cells; ls=pd.read_csv('../map3d_check/lists.csv.gz'); ss=pd.read_csv('../map3d_check/species.csv.gz').set_index('taxon_id').species; nm=pd.read_csv(DB+'species_names.csv.gz').drop_duplicates('name_in_source').set_index('name_in_source').accepted_key; ix_={i:nm.get(k,kk.get(k,k)) for i,k in ss.items()}; RG={}
for c_,q_ in zip(ls.id,ls.taxa.astype(str)):
    for i_ in q_.replace(';',' ').replace(',',' ').split(): RG.setdefault(ix_[int(i_)],set()).add(c_)
RG=pd.Series(RG)
def B(name,keys,fam,x,vals,genus=False,n=N,cells=RG,touch=False):
    d=[k for k in keys if k in cells.index and len(cells[k])>=3 and np.isfinite(vals.get(k,np.nan))]; v=np.array([vals[k] for k in d],float); G=cm.cov_of(np.array([back.get(k,k) for k in d])); i,j=np.triu_indices(len(d),1); f=np.array([fam[k] for k in d]); g=np.array([k.split('_')[0] for k in d]); m=(g[i]==g[j]) if genus else (f[i]==f[j]); i,j=i[m],j[m]
    if touch: w_=np.array([bool(cells[d[a]]&cells[d[b]]) for a,b in zip(i,j)]); i,j=i[w_],j[w_]
    ov=np.array([len(cells[d[a]]&cells[d[b]])/min(len(cells[d[a]]),len(cells[d[b]])) for a,b in zip(i,j)]); C_=np.column_stack([np.ones(len(i)),rankdata(G[i,j])]); H_=lambda y:y-(y@C_)@np.linalg.pinv(C_); y=H_(rankdata(ov)); y/=np.sqrt((y*y).sum())
    def st(V):
        o=[]
        for q in np.array_split(V,max(1,len(V)//500)): z=H_(rankdata(np.abs(q[:,i]-q[:,j]),axis=1)); o.append((z@y)/np.sqrt((z*z).sum(1)))
        return np.concatenate(o)
    o=st(v[None])[0]; s,b=nulls(v,np.array(d),n=n); s,b=st(s),st(b); r=dict(test='B',group=name+(' (same genus)' if genus else ''),trait=x,units=len(i),species=len(d),observed=o,expected=s.mean(),effect=(o-s.mean())/s.std(),p_shuffle=P2(o,s),p_tree=P2(o,b),effect_tree=(o-b.mean())/b.std()); R.append(r); return r
for x in('finger','mass','low'): A('fruit-eaters',FR,x)
for x in('low','mass','finger'): A('insect-eaters',IN,x)
aer=IN[~IN.key.str.startswith(('nyctophilus','myotis','plecotus','barbastella','corynorhinus','antrozous'))]
for x in('low','mass'): A('insect-eaters, aerial only',aer,x)
for g,G,x in(('fruit-eaters',FR,'finger'),('insect-eaters',IN,'low')): A(g+', 4+ species',G,x,4)
# B uses every species of the group in the database, not only the surveyed ones
f3=pd.read_csv('../all_families_v1/results/finger_values.csv') if os.path.exists('../all_families_v1/results/finger_values.csv') else None
dbf=t[(t.index.map(sp)=='Phyllostomidae')&(t.foraging_group.eq('fruit')|(t.diet_fruit_pct>=70))].index; hd=HD|{'Phyllostomidae','Pteropodidae'}; dbi=t[(~t.index.map(sp).isin(hd))&(t.diet_invertebrate_pct.fillna(0)>=90)].index.difference(list(HDS)); lv=pd.read_csv('../complete_v1/inputs/traits.csv'); bad=set(lv[lv.bone_level>3].taxon_key.map(lambda k:kk.get(k,k)))
val=dict(finger={k:np.log(v) for k,v in t.digit3_over_digit5.dropna().items() if k not in bad and v>0},low={k:-np.log(v) for k,v in t.peak_frequency_khz.dropna().items()},mass={k:np.log(v) for k,v in t.mass_g.dropna().items()})
keep=[k for k in dbi if k in val['low']]
for kw,tag in(({},''),(dict(genus=True),''),(dict(touch=True),', ranges touching')):
    for x in('finger','mass','low'): B('fruit-eaters'+tag,list(dbf),sp,x,val[x],**kw)
    for x in('low','mass'): B('insect-eaters'+tag,keep,sp,x,val[x],**kw)
for x in('low','mass'): B('insect-eaters, occurrence records',keep,sp,x,val[x],cells=OCC)
R=pd.DataFrame(R); M=R[(R.group.isin(['fruit-eaters','insect-eaters']))&(((R.group=='fruit-eaters')&(R.trait=='finger'))|((R.group=='insect-eaters')&(R.trait=='low')))].copy(); M['p']=M[['p_shuffle','p_tree']].max(axis=1); M=M.sort_values('p'); M['holm']=np.minimum(1,np.maximum.accumulate(M.p.values*np.arange(len(M),0,-1))); R['holm_main']=M.holm.reindex(R.index); R.to_csv('results/tests.csv',index=False); pd.set_option('display.width',250); print(R.round(4).to_string())
# sisters
s=pd.read_csv(DB+'sister_species.csv.gz'); s=s[~s.family.isin(HD)]; r=np.random.default_rng(3)
for x in('low','mass'):
    q=s.assign(da=s.a_accepted.map(val[x]),db=s.b_accepted.map(val[x])).dropna(subset=['da','db','jaccard']); q=q[~q.a_accepted.isin(HDS)&~q.b_accepted.isin(HDS)]
    for nm,h in(('all',q),('not Phyllostomidae or Pteropodidae',q[~q.family.isin(['Phyllostomidae','Pteropodidae'])])):
        C_=np.column_stack([np.ones(len(h)),rankdata(h.age_ma)]); H_=lambda y:y-C_@np.linalg.lstsq(C_,y,rcond=None)[0]; a,b=H_(rankdata((h.da-h.db).abs())),H_(rankdata(h.jaccard)); o=np.corrcoef(a,b)[0,1]; z=[np.corrcoef(a,r.permutation(b))[0,1] for _ in range(4999)]; print('sisters',x,nm,len(h),round(o,3),'P',round(P2(o,np.array(z)),4))
