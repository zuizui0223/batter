"""Within-forest tests of realized shares. External source outcomes are descriptive only."""
from analysis import *
def external(a):
    spec=a[a.d.notna()&a.guild.ne('other')].drop_duplicates('sp').set_index('sp')[['d','guild']]
    z=pd.read_csv(D/'iwokrama.csv').set_index('sp')
    z['y']=z.upper_pct46/100;z['forest']='Iwokrama';z['N']=np.nan
    p=pd.read_csv(D/'pakitza.csv')
    p=p[(p.N_printed==p.n_cells)&(p.n_cells>=5)].copy()
    p['y']=1-p.h0_5/p.n_cells;p['sp']=p.taxon_original.str.lower().str.replace(' ','_')
    p['forest']='Pakitza';p['N']=p.n_cells
    assert len(z)==73 and len(p)==23
    t=pd.concat([z,p.set_index('sp')])[['forest','y','N']].join(spec,how='inner').reset_index()
    assert not t.duplicated(['forest','sp']).any()
    save(t,'external')
    return t
def assess():
    a,_=inputs();results=[];by=[];gdetails=[]
    for num,tag in enumerate(['main','n10','strict_diet','spec2','no_blood','no_Madre','zero','vertical_all','external']):
        z=external(a) if tag=='external' else cohort(a,tag)
        cells=[];rng=np.random.default_rng(86120+num)
        for f,s in z.groupby('forest'):
            s=s.sort_values(['guild','sp']).reset_index(drop=True)
            n=len(s);k=sum(s.guild=='animal')
            if min(k,n-k)<1 or n<3:continue
            indices=np.arange(n)
            approx=math.comb(n,k)>500000
            if approx:
                label=np.vstack([indices[:k],np.argsort(rng.random((B,n)),axis=1)[:,:k]])
            else:label=np.array(list(combinations(indices,k)),int)
            null=np.array([mpd(s[x].fillna(0),indices[None,:])[0] for x in ['d','y']])
            mask=np.ones((len(label),n),dtype=bool)
            mask[np.arange(len(label))[:,None],label]=False
            comp=np.where(mask)[1].reshape(len(label),n-k)
            v=[]
            for name,sets in [('animal',label),('fruit',comp)]:
                if sets.shape[1]<2:continue
                one=np.c_[mpd(s.d.fillna(0),sets),mpd(s.y,sets)]
                v.append(one)
                gdetails.append(dict(scenario=tag,forest=f,guild=name,k=sets.shape[1],species='|'.join(s.sp[sets[0]]),d_obs=one[0,0] if tag!='vertical_all' else np.nan,
                    d_expected=null[0] if tag!='vertical_all' else np.nan,q_obs=one[0,1],q_expected=null[1]))
            v=np.mean(v,axis=0)
            assert np.allclose(v.mean(axis=0),null,atol=.002 if approx else 1e-10)
            c,sim=test_cell(tag,f,'both',s.sp.tolist(),np.full(len(v),1/len(v)),0,v,rng)
            if approx:
                sim=v[1:];c['combinations']=math.comb(n,k);c['p_observed_set']=1/c['combinations']
                for j,ax in enumerate(['d','q']):
                    c[ax+'_null']=null[j];c[ax+'_diff']=v[0,j]-null[j]
            c['sampled_cell']=approx;c['animal']=k;c['fruit']=n-k
            if tag=='vertical_all':
                for key in list(c):
                    if key.startswith('d_'):c[key]=np.nan
            cells.append((c,sim));by.append(c)
            if tag=='external':print(f,c)
        if tag!='external':
            summary,per=combine(cells,only_q=tag=='vertical_all')
            results.extend(summary)
    save(results,'local');save(by,'local_sites');save(gdetails,'local_guilds')
    print(pd.DataFrame(results)[['scenario','axis','forests','species','observed','expected','p_high','p_low']].round(4).to_string(index=False))
if __name__=='__main__':assess()
