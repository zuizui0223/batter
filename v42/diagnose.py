"""Additional exploratory checks after seeing the local and regional contrasts."""
from analysis import *
from itertools import permutations,product
from scipy.stats import rankdata
def repeat_labels(z):
    # Enumerate all choices of fruit labels, retaining the number for every scored forest
    # and the number of distinct fruit species. One immutable label for each species.
    ans=[];every=[]
    for tag in ['main','family','strict_diet','n10']:
        s=cohort(z,tag)
        if tag=='family':
            genera='artibeus carollia desmodus lophostoma mesophylla phyllostomus platyrrhinus rhinophylla sturnira trachops uroderma'.split()
            s=s[s.sp.str.split('_').str[0].isin(genera)]
        s=s[s.groupby('forest').guild.transform('nunique').eq(2)&s.groupby('forest').sp.transform('size').ge(3)].copy()
        spp=s.sp.value_counts().sort_index().sort_values(ascending=False,kind='stable').index
        g=s.drop_duplicates('sp').set_index('sp').loc[spp].guild
        a=pd.crosstab(s.sp,s.forest).loc[spp].values
        a=np.c_[a,np.ones(len(a),dtype=int)]
        left=np.vstack([np.cumsum(a[::-1],axis=0)[::-1],np.zeros(a.shape[1],int)])
        goal=g.eq('fruit').values.astype(int)
        def search(i,remain,path):
            if (remain<0).any() or (remain>left[i]).any():return
            if i==len(spp):
                yield path
                return
            yield from search(i+1,remain-a[i],path+[1])
            yield from search(i+1,remain,path+[0])
        cases=np.array(list(search(0,goal@a,[])),dtype=int)
        assert ((cases@a)==goal@a).all()
        obs=np.flatnonzero((cases==goal).all(1)).item()
        v=[]
        for f,t in s.groupby('forest'):
            idx=spp.get_indexer(t.sp)
            assert min(idx)>=0
            loc=cases[:,idx]
            w=[]
            for code in [0,1]:
                k=int((loc[0]==code).sum())
                if k<2:continue
                ids=np.where(loc==code)[1].reshape(len(loc),k)
                w.append(np.c_[mpd(t.d,ids),mpd(t.y,ids)])
            v.append(np.mean(w,axis=0))
        v=np.mean(v,axis=0)
        for j,ax in enumerate(['d','q']):
            m=v[:,j]
            ans.append(dict(scenario=tag,axis=ax,forests=s.forest.nunique(),species=len(spp),assignments=len(cases),mobile_species=(cases.min(0)!=cases.max(0)).sum(),obs=m[obs],expected=m.mean(),
              diff=m[obs]-m.mean(),p_low=np.mean(m<=m[obs]+1e-12),p_high=np.mean(m>=m[obs]-1e-12)))
        for j,r in enumerate(cases):
            every.append(dict(scenario=tag,fruit_species='|'.join(spp[r==1]),observed=int(j==obs),d=v[j,0],q=v[j,1]))
    save(ans,'consistent');save(every,'consistent_sets')
    print(pd.DataFrame(ans).round(5).to_string(index=False))
def by_forest(a):
    # Association conditional on membership. Every permutation keeps one d for each
    # species across all forests. Scores are concordance and correlation of |gaps|.
    out=[];rows=[]
    for it,tag in enumerate(['main','n10','strict_diet','spec2','no_blood','zero','no_Madre']):
        s=cohort(a,tag)
        s=s[s.groupby(['forest','guild']).sp.transform('size')>=3].copy()
        trait=s.drop_duplicates('sp').set_index('sp').sort_index()
        holder=[]
        for (f,g),x in s.groupby(['forest','guild']):
            i,j=np.triu_indices(len(x),1)
            idx=trait.index.get_indexer(x.sp);dy=(x.y.values[i]-x.y.values[j])
            dx=x.d.values[i]-x.d.values[j]
            mask=abs(dy)>1e-12
            if not mask.any():continue
            # Pairwise correct order, observed ties omitted, predicted ties half.
            acc=(1+np.sign(dx[mask])*np.sign(dy[mask])).mean()/2
            def center(t):return t-t.mean()
            ay=center(abs(dy));ax=center(abs(dx))
            if not ay.any() or not ax.any():continue
            corr=ax@ay/(np.linalg.norm(ax)*np.linalg.norm(ay))
            rows.append(dict(scenario=tag,forest=f,guild=g,n=len(x),npairs=len(dy),ordered=mask.sum(),accuracy=acc,gap_r=corr))
            holder.append((f,g,idx[i],idx[j],dy,mask,ay/np.linalg.norm(ay),acc,corr))
        for partition in ['guild','genus']:
            blocks=trait.groupby([trait.guild] if partition=='guild' else [trait.guild,trait.index.str.split('_').str[0]]).indices
            rng=np.random.default_rng(38620+it);d=trait.d.values
            if partition=='guild':
                loc=np.broadcast_to(np.arange(len(d)),(B,len(d))).copy()
                for idx in blocks.values():loc[:,idx]=idx[np.argsort(rng.random((B,len(idx))),axis=1)]
                loc=np.vstack([np.arange(len(d)),loc])
            else:
                groups=list(blocks.values())
                loc=np.tile(np.arange(len(d)),(math.prod(math.factorial(len(b)) for b in groups),1))
                for j,case in enumerate(product(*[list(permutations(b)) for b in groups])):
                    for b,k in zip(groups,case):loc[j,b]=k
            assert np.all(loc[0]==np.arange(len(d)))
            vals=[]
            for f,g,i,j,dy,mask,ay,acc,corr in holder:
                dx=d[loc[:,i]]-d[loc[:,j]]
                acc_vec=.5+.5*(np.sign(dx[:,mask])@np.sign(dy[mask]))/mask.sum()
                x=np.abs(dx);x-=x.mean(1)[:,None]
                r_vec=(x@ay)/np.linalg.norm(x,axis=1)
                assert abs(acc_vec[0]-acc)<1e-10 and abs(r_vec[0]-corr)<1e-10
                vals.append(np.c_[acc_vec,r_vec])
            for group in ['all','fruit','animal']:
                ix=[i for i,(_,g,*_) in enumerate(holder) if group=='all' or g==group]
                if not ix:continue
                forests=sorted(set(holder[i][0] for i in ix))
                vv=np.mean([np.mean([vals[i] for i in ix if holder[i][0]==f],axis=0) for f in forests],axis=0)
                for j,key in enumerate(['accuracy','gap_r']):
                    v=vv[:,j]
                    out.append(dict(scenario=tag,permuted_within=partition,group=group,metric=key,forests=len(forests),cells=len(ix),
                        species=len(set(int(t) for i in ix for t in np.r_[holder[i][2],holder[i][3]])),ordered_pairs=sum(holder[i][5].sum() for i in ix),
                        value=v[0],expected=v.mean() if partition=='genus' else v[1:].mean(),p_high=np.mean(v>=v[0]-1e-10),perms_or_draws_plus_one=len(v)))
    save(out,'within_guild');save(rows,'within_guild_sites')
    print(pd.DataFrame(out).query("scenario=='main'").round(5).to_string(index=False))
def reconstruct():
    r=pd.read_csv(D/'ref2018.csv')
    r['third']=r[['P31','P32','P33','P34']].sum(axis=1);r['fifth']=r[['P51','P52','P53']].sum(axis=1)
    r['log_ratio']=np.log(r.third/r.fifth)
    save(r,'sex_bones')
    out=[]
    for k,t in r.groupby('taxon_key'):
        p=t.set_index('sex').log_ratio;d=np.log((t.third@t.n)/(t.fifth@t.n))
        out.append(dict(sp=k,n=t.n.sum(),weighted_d=d,male=p.M,female=p.F,female_minus_male=p.F-p.M))
    save(out,'sex_summary')
if __name__=='__main__':
    a,d=inputs()
    repeat_labels(a);reconstruct();by_forest(a)
