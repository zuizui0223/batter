"""Shared loader and tests. Reads only files in inputs/ and ../bandwidth_v2/inputs/."""
import pathlib,warnings,numpy as np,pandas as pd; warnings.filterwarnings('ignore')
from scipy.optimize import minimize
from scipy.stats import spearmanr, t as tdist
from scipy.linalg import null_space,block_diag,cho_factor,cho_solve
HERE=pathlib.Path(__file__).resolve().parent; IN=HERE/'inputs'; OUT=HERE/'results'; OUT.mkdir(exist_ok=True)
rng=np.random.default_rng(20261225)
D=pd.read_csv(IN/'surveys.csv',float_precision='round_trip'); SP=pd.read_csv(IN/'species.csv',float_precision='round_trip').set_index('taxon_key'); ALL=pd.read_csv(IN/'all_counts.csv',float_precision='round_trip')
SP['hdc']=SP.hdc.map({True:True,False:False,'True':True,'False':False})
for c in SP.columns: D[c]=D.taxon_key.map(SP[c])
D['hdc']=D.hdc.astype(bool); D['tree']=D.taxon_key; D['genus']=D.taxon_key.str.split('_').str[0]; D['pfn']=-D.lp
z=np.load(IN/'phylogeny_mean20.npz'); names=pd.Index(z['names']); K=z['K']
fam=pd.read_csv(IN/'family_species.csv').set_index('taxon_key').family; gf=pd.read_csv(IN/'family_genus.csv').set_index('genus').family
syn={'hsunycteris_thomasi':'lonchophylla_thomasi','gardnerycteris_crenulata':'mimon_crenulatum','lophostoma_silvicola':'lophostoma_silvicolum','dermanura_gnomus':'dermanura_gnoma','cnephaeus_nilssonii':'eptesicus_nilssonii','cnephaeus_serotinus':'eptesicus_serotinus','neoeptesicus_brasiliensis':'eptesicus_brasiliensis','neoeptesicus_furinalis':'eptesicus_furinalis','neoeptesicus_chiriquinus':'eptesicus_chiriquinus','artibeus_anderseni':'dermanura_anderseni','artibeus_cinereus':'dermanura_cinerea','artibeus_glaucus':'dermanura_glauca','artibeus_gnomus':'dermanura_gnoma'}
old=lambda k: syn.get(k,k)
fr={'ametrida','artibeus','dermanura','carollia','mesophylla','platyrrhinus','rhinophylla','sturnira','uroderma','vampyressa','chiroderma','vampyriscus','pygoderma','enchisthenes','sphaeronycteris','centurio'}; ne={'anoura','glossophaga','lonchophylla','choeroniscus','lionycteris','hylonycteris','lichonycteris'}
fams=pd.concat([fam,pd.Series({n:gf.get(n.split('_')[0]) for n in names if n not in fam.index})]); fams=fams[~fams.index.duplicated()]
nf=np.array([fams.get(n) for n in names],dtype=object); ng=np.array([n.split('_')[0] for n in names]); iu=np.triu_indices(len(names),1); sg=ng[iu[0]]==ng[iu[1]]; sf=(nf[iu[0]]==nf[iu[1]])&~sg; wg=K[iu][sg].mean(); wf=K[iu][sf].mean(); bf=K[iu][~sg&~sf].mean()
def cov_of(S):
    S=list(S); M=np.eye(len(S)); ix=[names.get_loc(s) if s in names else -1 for s in S]
    for a in range(len(S)):
        for b in range(a):
            if ix[a]>=0 and ix[b]>=0: v=K[ix[a],ix[b]]
            else:
                ga,gb=S[a].split('_')[0],S[b].split('_')[0]; fa,fb=fams.get(S[a],gf.get(ga)),fams.get(S[b],gf.get(gb)); v=wg if ga==gb else wf if fa==fb else bf
            M[a,b]=M[b,a]=v
    w,V=np.linalg.eigh(M); return V@np.diag(np.clip(w,1e-6,None))@V.T
def dy(d):
    a=[]; 
    for p,ix in d.groupby('panel_id',sort=False).indices.items():
        if len(ix)>1: i,j=np.triu_indices(len(ix),1); a.append((ix[i],ix[j]))
    return np.concatenate([x[0] for x in a]),np.concatenate([x[1] for x in a])
def test(d,x,label,n=9999,extra=None):
    d=d[d[x].notna()]; 
    if extra: d=d[d[extra].notna()]
    d=d[d.groupby('panel_id').taxon_key.transform('size')>=2].reset_index(drop=True); S=np.unique(d.taxon_key); si=pd.Index(S).get_indexer(d.taxon_key); I,J=dy(d); a,b=si[I],si[J]; v=d.groupby('taxon_key')[x].first()[S].values
    q=d.q.values*100; g=np.abs(q[I]-q[J]); s=np.sign(np.round(q[I]-q[J],9)); L_=d.landscape_id.values[I]; F=pd.factorize(L_)[0]; nF=F.max()+1; pan=pd.factorize(d.panel_id)[0][I]
    np_=np.bincount(pan); pl=pd.Series(L_).groupby(pan).first(); npl=pl.map(pl.value_counts()).values; w=1/(np_[pan]*npl[pan])     # panels equal inside a forest, forests equal
    u=np.unique(np.sort(np.c_[a,b],1),axis=0); sw=np.sqrt(w); cen=lambda z:z-(np.bincount(pan,z*w)/np.bincount(pan,w))[pan]; Y=cen(g)*sw
    E=None
    if extra: e=d.groupby('taxon_key')[extra].first()[S].values; E=cen(np.abs(e[a]-e[b]))*sw
    dk=pd.factorize(np.minimum(a,b)*10000+np.maximum(a,b))[0]
    def stat(v):
        W=np.abs(v[a]-v[b]); W0=np.abs(v[u[:,0]]-v[u[:,1]]); X=cen(W/W0.std())*sw; 
        be=(X@Y)/(X@X) if E is None else np.linalg.lstsq(np.c_[X,E],Y,rcond=None)[0][0]
        far=W>np.median(W0); n1=np.bincount(F,w*far,nF); n0=np.bincount(F,w*~far,nF); ok=(n1>0)&(n0>0); A=np.bincount(F,w*g*~far,nF)[ok]/n0[ok]; B=np.bincount(F,w*g*far,nF)[ok]/n1[ok]
        sgn=np.sign(v[a]-v[b]); o=(sgn!=0)&(s!=0); h=np.bincount(dk[o],(sgn==s)[o],dk.max()+1); c=np.bincount(dk[o],minlength=dk.max()+1); m=c>0
        return be,(B-A).mean() if ok.any() else 0,(h[m]/c[m]).mean()*100,A.mean() if ok.any() else np.nan,B.mean() if ok.any() else np.nan,ok.sum(),(B>A).sum()
    o=stat(v); C=np.linalg.cholesky(cov_of(S)+1e-8*np.eye(len(S))); pm=np.array([stat(rng.permutation(v))[:3] for _ in range(n)]); bm=np.array([stat(C@rng.standard_normal(len(S)))[:3] for _ in range(n)]); P=lambda Z,k:(1+(Z[:,k]>=o[k]-1e-12).sum())/(n+1)
    return dict(set=label,forests=nF,species=len(S),dyads=len(u),similar=o[3],different=o[4],forests_both=int(o[5]),wider=int(o[6]),gap_p_shuffle=P(pm,1),gap_p_tree=P(bm,1),slope=o[0],slope_p_shuffle=P(pm,0),slope_p_tree=P(bm,0),order_pct=o[2],order_p_shuffle=P(pm,2),order_p_tree=P(bm,2))
bad=['Pinkaiti','Catuaba','Tolima','PedrasGrandes']; ca=D[D.method=='capture']; ac=D[(D.method=='acoustic')&~D.hdc]; ie=ac[(ac.inv>=90)&(ac.landscape_id!='Greensboro')]; ph=ca[ca.fam=='Phyllostomidae']
TR={'narrow band':'lb','low pitch':'pfn','long call':'dur','body mass':'mass','forearm':'fa','aspect ratio':'ar','wing loading':'wl','finger ratio':'lr'}
def reml(X,y,Ds):
    B=null_space(X.T) if X.shape[1] else np.eye(len(y)); r=B.T@y; H=np.array([B.T@Q@B for Q in Ds]); I=np.eye(len(r))
    def obj(h): c=cho_factor(I+np.tensordot(h,H,axes=1)); inv=cho_solve(c,I); w=inv@r; v=r@w/len(r); return 2*np.log(np.diag(c[0])).sum()+len(r)*np.log(v),np.einsum('ij,kij->k',inv-np.outer(w,w)/v,H)
    o=minimize(obj,np.full(len(Ds),.25),jac=True,bounds=[(0,1e4)]*len(Ds),method='L-BFGS-B'); c=cho_factor(np.eye(len(y))+np.tensordot(o.x,np.array(Ds),axes=1)); W=cho_solve(c,X); C=np.linalg.inv(X.T@W); be=C@W.T@y; e=y-X@be; return be,C*(e@cho_solve(c,e)/len(r))
def rankfit(d,xs,fixed=None,inter=None,minp=3):
    d=d.dropna(subset=xs).copy(); d=d[d.groupby('panel_id').taxon_key.transform('size')>=minp].sort_values(['panel_id','taxon_key']).reset_index(drop=True)
    d['y']=d.groupby('panel_id').q.rank(); m=d.groupby('panel_id').taxon_key.transform('size'); d['y']=(d.y-1)/(m-1)-.5
    sp=d.drop_duplicates('taxon_key'); Z={x:(d[x]-sp[x].mean())/sp[x].std() for x in xs}; X=[Z[x].values for x in xs]; nm=list(xs)
    if fixed is not None:
        for g in sorted(d[fixed].dropna().unique())[1:]: X.append((d[fixed]==g).values.astype(float)); nm.append('g:'+str(g))
    if inter is not None:
        h=(d[inter[1]]==inter[2]).values.astype(float)
        for x in inter[0]: X.append(Z[x].values*h); nm.append(x+':'+inter[2])
    Q=block_diag(*[null_space(np.ones((1,n))).T for n in d.groupby('panel_id',sort=False).size()]); X=Q@np.column_stack(X); keep=[i for i in range(X.shape[1]) if np.abs(X[:,i]).max()>1e-9]; X=X[:,keep]; nm=[nm[i] for i in keep]
    S=np.unique(d.taxon_key); Zs=Q@np.eye(len(S))[pd.Index(S).get_indexer(d.taxon_key)]; F=pd.get_dummies(d.landscape_id,dtype=float).values; Ds=[Zs@cov_of(S)@Zs.T,Zs@Zs.T]+[(lambda A:A@A.T)(Q@(F*Z[x].values[:,None])) for x in xs[:1]]
    if np.linalg.matrix_rank(X)<X.shape[1]: return None
    be,C=reml(X,Q@d.y.values,Ds); n=d.landscape_id.nunique(); return dict(nm=nm,b=be,C=C,df=n-1,species=len(S),forests=n,panels=d.panel_id.nunique())
def out(r,x):
    i=r['nm'].index(x); s=np.sqrt(r['C'][i,i]); c=tdist.ppf(.975,r['df']); return r['b'][i],r['b'][i]-c*s,r['b'][i]+c*s,2*tdist.sf(abs(r['b'][i]/s),r['df'])
fmt=lambda o:f'{o[0]:+.3f} [{o[1]:+.3f},{o[2]:+.3f}] p={o[3]:.3f}'
