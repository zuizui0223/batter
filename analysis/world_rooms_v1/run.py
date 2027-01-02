"""python3 run.py > results/log.txt : see PLAN.md"""
import os,sys,io,contextlib; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1'))
with contextlib.redirect_stdout(io.StringIO()): from lib import cm,back
os.chdir(HERE); import numpy as np,pandas as pd; from scipy.optimize import minimize; from scipy.stats import spearmanr; from scipy.linalg import cho_factor,cho_solve
T='../../database/tables/'; rng=np.random.default_rng(77); G=lambda k:k.split('_')[0]; t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); SP=pd.read_csv('../map3d_check/species.csv.gz'); nm=pd.read_csv(T+'species_names.csv.gz').drop_duplicates('name_in_source').set_index('name_in_source').accepted_key; SP['k']=SP.species.map(nm).fillna(SP.species); SP=SP[SP.k.isin(t.index)]; fam=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family
N=pd.read_csv('../hidden_floors_v1/results/rows.csv')[['forest','key','post','n']]; N['survey']='net '+N.forest; R=pd.read_csv('../sound_floors_v1/results/recordings.csv')[['region','key','y','n']].rename(columns={'region':'forest','y':'post'}); R['survey']='mic '+R.forest; R['post']=R.post.clip(.03,.97); Y=pd.concat([N.assign(mic=0.),R.assign(mic=1.)],ignore_index=True); Y['z']=np.log(Y.post.clip(.03,.97)/(1-Y.post.clip(.03,.97)))
K=sorted(set(SP.k)|set(Y.key)); ix={k:i for i,k in enumerate(K)}; F=np.array([str(fam.get(k,'')) for k in K]); GE=np.array([G(k) for k in K]); C=cm.cov_of(np.array([back.get(k,k) for k in K])); C=C/np.sqrt(np.outer(np.diag(C),np.diag(C))); Kg=(GE[:,None]==GE[None]).astype(float); print('species %d, height rows %d from %d surveys, species with a measured height %d'%(len(K),len(Y),Y.survey.nunique(),Y.key.nunique()))
# food kinds
CF={'Rhinolophidae','Hipposideridae','Rhinonycteridae'}; par=('pteronotus_parnellii','pteronotus_rubiginosus','pteronotus_alitonus','pteronotus_mesoamericanus','pteronotus_mexicanus','pteronotus_portoricensis'); rev=t.foraging_group.reindex(K).replace({'trawl':'aerial'}); dp=t.reindex(K); maj={}
for g in set(GE): m=rev[GE==g].dropna(); maj[g]=m.mode().iloc[0] if len(m) else None
food=[];how=[]
for k,f,g in zip(K,F,GE):
    r=rev[k]
    if f in CF or k.startswith(par): a,h='flutter','reviewed or family'
    elif isinstance(r,str): a,h=r,'reviewed'
    elif f=='Pteropodidae': a,h=('nectar' if dp.diet_nectar_pct[k]>=50 else 'fruit'),'diet'
    elif dp.diet_fruit_pct[k]>=50: a,h='fruit','diet'
    elif dp.diet_nectar_pct[k]>=50: a,h='nectar','diet'
    elif maj[g] and maj[g]!='flutter': a,h=maj[g],'genus'
    else: a,h=('animal_glean' if f in('Megadermatidae','Nycteridae','Phyllostomidae','Thyropteridae') else 'aerial'),'family'
    food.append(a);how.append(h)
food=np.array(food); print('food kinds',pd.Series(food).value_counts().to_dict(),'| source',pd.Series(how).value_counts().to_dict())
# missing traits from relatives
def fill(v,lab):
    o=np.isfinite(v); m,s=v[o].mean(),v[o].std(); y=(v[o]-m)/s; best=None
    for a in(.5,.7,.85):
        for b in(.1,.25):
            A=a*C+b*Kg; V=A[np.ix_(o,o)]+(1-a*.999)*np.eye(o.sum())*.5; c=cho_factor(V); ll=-.5*y@cho_solve(c,y)-np.log(np.diag(c[0])).sum()
            if best is None or ll>best[0]: best=(ll,a,b,A[:,o]@cho_solve(c,y))
    z=best[3].copy(); z[o]=y; print('%s: measured %d of %d'%(lab,o.sum(),len(v))); return z
fing=fill(np.log(dp.digit3_over_digit5.values.astype(float)),'finger ratio'); low=fill(-np.log(dp.peak_frequency_khz.values.astype(float)),'voice'); hunt=~np.isin(food,['fruit','nectar']); cols=sorted(set(food)); X0=np.column_stack([np.ones(len(K)),fing,np.where(hunt,low,0)]+[(food==c).astype(float) for c in cols]); names=['all','finger','low voice of hunters']+cols
i=Y.key.map(ix).values; S=pd.factorize(Y.survey)[0]; Ks=(S[:,None]==S[None]).astype(float); X=np.column_stack([X0[i],Y.mic.values-.5]); pv=np.array([4,1,1]+[1]*len(cols)+[1.]); XX=(X*pv)@X.T; same=(i[:,None]==i[None]).astype(float); CC=C[np.ix_(i,i)]; GG=Kg[np.ix_(i,i)]; y=Y.z.values; I=np.eye(len(y)); nv=1/np.maximum(Y.n.fillna(20).values,3)
def cov(p): a=np.exp(p); return XX+a[0]*CC+a[1]*GG+a[2]*same+a[3]*Ks+a[4]*I+a[5]*np.diag(nv)
def nll(p):
    try: c=cho_factor(cov(p))
    except Exception: return 1e9
    return .5*y@cho_solve(c,y)+np.log(np.diag(c[0])).sum()+.05*(p**2).sum()
p=minimize(nll,np.log([.5,.3,.3,.3,.5,1.]),method='Nelder-Mead',options=dict(maxiter=260,fatol=.02)).x; a=np.exp(p); print('variance: tree %.2f genus %.2f species %.2f survey %.2f left %.2f'%tuple(a[:5]))
def predict(tr,who): # mean for an average survey; rows tr are used
    V=cov(p)[np.ix_(tr,tr)]; c=cho_factor(V); k_=(X0[who]*pv[:-1])@X[tr][:,:-1].T+a[0]*C[np.ix_(who,i[tr])]+a[1]*Kg[np.ix_(who,i[tr])]+a[2]*(who[:,None]==i[tr][None]); mu=k_@cho_solve(c,y[tr]); pr=(X0[who]*pv[:-1])@X0[who].T+a[0]*C[np.ix_(who,who)]+a[1]*Kg[np.ix_(who,who)]+a[2]*np.eye(len(who)); return mu,pr-k_@cho_solve(c,k_.T)
al=np.arange(len(y)); c=cho_factor(cov(p)); w=(X*pv).T@cho_solve(c,y); W=np.diag(pv)-(X*pv).T@cho_solve(c,X*pv); print('effects (log odds): '+', '.join('%s %+.2f (sd %.2f)'%(n,w[j],np.sqrt(W[j,j])) for j,n in enumerate(names) if j in(1,2)))
# check: hide a genus
H=np.full(len(y),np.nan)
for g in set(GE[i]): te=np.where(GE[i]==g)[0]; tr=np.setdiff1d(al,te); H[te]=predict(tr,i[te])[0]
old=SP.drop_duplicates('k').set_index('k').p_upper; Y['hid']=H; Y['old']=Y.key.map(old); Y['world']=np.where(Y.key.map(fam).eq('Pteropodidae'),'x',''); 
def wr(D,c): r=[(spearmanr(h[c],h.z)[0],len(h)-3) for _,h in D.dropna(subset=[c]).groupby('survey') if len(h)>=5]; r=np.array([x for x in r if np.isfinite(x[0])]); return np.tanh(np.average(np.arctanh(np.clip(r[:,0],-.97,.97)),weights=r[:,1])),(r[:,0]>0).sum(),len(r)
for lab,D in(('nets',Y[Y.mic==0]),('recordings',Y[Y.mic==1])): print('check, genus hidden, %s: rank agreement inside surveys %.2f (%d of %d positive); earlier map (had seen many of these species) %.2f (%d of %d)'%(lab,*wr(D,'hid'),*wr(D,'old')))
Y['ow']=Y.survey.isin(set('net '+N[N.key.map(fam).eq('Pteropodidae')].forest)); print('   Old World nets only: %.2f (%d of %d)'%wr(Y[(Y.mic==0)&Y.ow],'hid'))
who=np.array([ix[k] for k in SP.k]); mu,V=predict(al,who); sg=lambda x:1/(1+np.exp(-x)); pu=sg(mu/np.sqrt(1+np.pi/8*np.diag(V))); SP=SP.assign(upper=pu,sd=np.sqrt(np.diag(V)),food=food[who],how=np.array(how)[who],measured_height=SP.k.isin(set(Y.key)).values,finger=fing[who],voice=low[who]); SP.to_csv('results/species.csv',index=False)
# cells
cells=pd.read_csv('../map3d_check/cells3d.csv.gz')[['id','row','col','forest','region']]; td=pd.read_csv('results/tree_density.csv.gz').set_index('id'); cells['old_forest']=cells.forest; cells['stems']=cells.id.map(td.stems); cells['forest']=(cells.stems>=20000).astype(int); rr,cc=cells.row.values,cells.col.values; cells['lon']=cc-180+.5; cells['lat']=np.degrees(np.arcsin(np.clip(1-(rr+.5)/71,-1,1)))
def reg(r,lo,la):
    if lo<-30: return 'North_America' if (la>=25 or (la>=23 and lo<-100)) else 'South_America'
    if r not in('other','North_America','South_America'): return r
    if (lo>=129 and la<1) or (lo>=112 and la<-11) or lo>=141 and la<20: return 'Australasia'
    if lo>=60: return 'East_Asia'
    return 'Africa' if la<20 or (lo>40 and la<12) else 'East_Asia' if lo>=34 else 'Europe'
cells['region']=[reg(*x) for x in zip(cells.region,cells.lon,cells.lat)]
ls=pd.read_csv('../map3d_check/lists.csv.gz').set_index('id').taxa.astype(str); pos={q:j for j,q in enumerate(SP.taxon_id)}; fo=pd.factorize(SP.food)[0]; ani=np.where(~np.isin(SP.food,['fruit','nectar','blood','omnivore']),99,fo)
L=[np.array([pos[int(v)] for v in ls[c].replace(';',' ').replace(',',' ').split() if int(v) in pos],int) for c in cells.id]
def calc(l,pu,fo):
    k=len(l); 
    if k<2: return np.nan,np.nan
    h=1-np.abs(pu[l][:,None]-pu[l][None]); e=fo[l][:,None]==fo[l][None]; z=(h*e).sum()-k; return z/(k*(k-1)),k/(1+z/k)
def food_only(l,fo): k=len(l); z=(fo[l][:,None]==fo[l][None]).sum()-k; return (z/(k*(k-1)),k/(1+z/k)) if k>1 else (np.nan,np.nan)
ch=np.linalg.cholesky(V+1e-6*np.eye(len(V))); ND=60; PD=np.array([sg(mu+ch@rng.standard_normal(len(mu))) for _ in range(ND)]).astype(np.float32) # overlap is averaged over draws: with means only, species with unknown height would look alike
Z_=np.abs(PD[:,:,None]-PD[:,None,:]).mean(0); H_=1-Z_; same_=lambda f:(f[:,None]==f[None]).astype(np.float32); M1,M0,M2=H_*same_(fo),same_(fo),H_*same_(ani)
def sh(l,M): k=len(l); return (M[np.ix_(l,l)].sum()-np.diag(M)[l].sum())/(k*(k-1)) if k>1 else np.nan
cells['S']=[len(l) for l in L]; 
for n_,M_ in(('share',M1),('share_food',M0),('share_one_insect',M2)): cells[n_]=[sh(l,M_) for l in L]
cells['rooms']=cells.S/(1+(cells.S-1)*cells.share); cells['rooms_food']=cells.S/(1+(cells.S-1)*cells.share_food); cells['upper']=[pu[l].sum() for l in L]; cells['lower']=[(1-pu[l]).sum() for l in L]; cells['measured']=[SP.measured_height.values[l].mean() if len(l) else np.nan for l in L]
def rao(l,w,x): w=w/w.sum(); m=(w*x).sum(); return 2*((w*x*x).sum()-m*m)
for n_,x in(('voice',low[who]),('hand',fing[who])):
    x=(x-x.mean())/x.std(); cells['q_'+n_+'_upper']=[rao(l,pu[l],x[l]) if len(l)>1 else np.nan for l in L]; cells['q_'+n_+'_lower']=[rao(l,1-pu[l],x[l]) if len(l)>1 else np.nan for l in L]
cells.to_csv('results/cells.csv.gz',index=False)
U=cells[(cells.forest==1)&(cells.S>=10)]; print('\nforest cells with 10+ species: %d'%len(U)); sub=[U[U.region==g].index.values for g in sorted(U.region.unique())]; sub=[rng.choice(x,min(len(x),60),replace=False) for x in sub]; dr=np.array([[np.median([calc(L[q],p_,fo)[0] for q in x]) for x in sub] for p_ in (sg(mu+ch@rng.standard_normal(len(mu))) for _ in range(200))]); dl=[]
M=U.groupby('region').agg(cells=('S','size'),S=('S','median'),share=('share','median'),rooms=('rooms','median'),share_food=('share_food','median'),share_one_insect=('share_one_insect','median'),q_voice_upper=('q_voice_upper','median'),q_voice_lower=('q_voice_lower','median'),q_hand_upper=('q_hand_upper','median'),q_hand_lower=('q_hand_lower','median'),measured=('measured','median')); M['lower_share']=(U.lower/U.S).groupby(U.region).median(); M['share_lo'],M['share_hi']=np.percentile(dr,[2.5,97.5],axis=0); M['rooms_at_30']=30/(1+29*M.share); print(M.round(2).to_string()); s0=sorted(U.region.unique()); j=s0.index('South_America'); print('share of roommates, South America lower than each region in draws: '+', '.join('%s %.0f%%'%(g,100*(dr[:,j]<dr[:,q]).mean()) for q,g in enumerate(s0) if q!=j))
b=U.assign(b=pd.cut(U.S,[9,20,40,60,130])); print('\nsame-room share by species number'); print(b.pivot_table(index='b',columns='region',values='share',aggfunc='median',observed=True).round(2).to_string()); print(b.pivot_table(index='b',columns='region',values='share',aggfunc='size',observed=True).to_string())
