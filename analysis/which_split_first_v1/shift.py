"""python3 shift.py > results/shift.txt : see PLAN2.md"""
import os,re,io,contextlib; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); src=open('run.py').read(); ns={'__file__':os.path.join(HERE,'run.py')}; exec(src[:src.index("class Height:")],ns); np,pd,t,fam,fg,chol,levels,G,H=[ns[k] for k in 'np pd t fam fg chol levels G H'.split()]; rng=np.random.default_rng(48); NB=4999
with contextlib.redirect_stdout(io.StringIO()): exec(src[src.index("# traits"):src.index("def main2(")],ns)
X,Z0,zero=ns['X'],ns['Z0'],ns['zero']; lg=ns['lg']; R=pd.read_csv('../sound_floors_v1/results/recordings.csv').rename(columns={'region':'forest'}); print('recordings columns',list(R.columns)[:12])
def effects(D,y):
    D=D.dropna(subset=[y]).copy(); out=[]
    # surveys that share no species cannot be compared: each connected part is its own block
    import networkx as nx; gr=nx.Graph(); gr.add_edges_from(('f|'+w+'|'+a,'s|'+w+'|'+b) for w,a,b in zip(D.world,D.forest,D.key)); part={n:q for q,c in enumerate(nx.connected_components(gr)) for n in c}; D['world']=[w+' %d'%part['f|'+w+'|'+a] for w,a in zip(D.world,D.forest)]
    for w,d in D.groupby('world'):
        while True:
            # largest connected part: drop surveys with fewer than 2 species
            k=d.groupby('forest').key.transform('nunique')>=2
            if k.all(): break
            d=d[k]
        if d.forest.nunique()<2 or len(d)-d.forest.nunique()-d.key.nunique()+1<5: print('  left out %s: %d surveys, %d species'%(w,d.forest.nunique(),d.key.nunique())); continue
        fo=pd.Categorical(d.forest); sp=pd.Categorical(d.key); A=np.hstack([np.eye(len(fo.categories))[fo.codes],np.eye(len(sp.categories))[sp.codes]]); P=np.linalg.pinv(A.T@A); b=P@A.T@d[y].values; r=d[y].values-A@b; df=len(d)-np.linalg.matrix_rank(A); s2=(r@r)/df; m=len(fo.categories); out.append((w,list(sp.categories),b[m:],s2,P[m:,m:],df,len(d),m))
    return out
def pairs_of(E):
    sp=[];v=[];blk=[];S=[]
    for w,k,b,s2,P,df,n,m in E: sp+=[(w,x) for x in k]; v.append(b); S.append(s2*P); blk+=[w]*len(k); print('  %s: %d rows, %d surveys, %d species, residual sd %.2f (df %d)'%(w,n,m,len(k),np.sqrt(s2),df))
    from scipy.linalg import block_diag; return [x for _,x in sp],np.concatenate(v),block_diag(*S),np.array(blk)
def study(sp,v,V,blk,lab,seedtrait=False,nb=NB,families=None,show=True):
    sp=np.array(sp); food=fg.reindex(sp).values; f=fam.reindex(sp).values.astype(str); k=np.array([isinstance(x,str) for x in food])&(f!='nan'); 
    if families: k&=np.isin(f,families)
    sp,v,V,blk,food,f=sp[k],v[k],V[np.ix_(k,k)],blk[k],food[k],f[k]; i,j,lv,g=levels(list(sp)); same=blk[i]==blk[j]; i,j,lv=i[same],j[same],lv[same]; E=food[i]!=food[j]; e=V[i,i]+V[j,j]-2*V[i,j]; d=lambda v:(v[...,i]-v[...,j])**2-e; D=d(v); far=(lv==2) if (lv==2).sum()>=20 and not families else np.ones(len(D),bool); W=1/(e+max(D.mean(),1e-6)); mn=lambda D,q,w=W:(D[...,q]*w[q]).sum(-1)/max(w[q].sum(),1e-12); c=[lv==0,(lv==1)&~E,(lv==1)&E]; o=[mn(D,q)/mn(D,far) for q in c]; n=[int(q.sum()) for q in c]; gf=pd.Series(food,index=g); 
    if n[2]<5 or n[1]<5: print('%-40s too few pairs %s'%(lab,n)); return
    u=np.unique(g); B=[]
    for _ in range(1999):
        cw=pd.Series(rng.choice(u,len(u))).value_counts(); ww=np.array([cw.get(x,0) for x in g],float); w=W*ww[i]*ww[j]; fr=mn(D,far,w); q=[mn(D,x,w)/fr if (w[x].sum()>0 and fr>0) else np.nan for x in c]; B.append(q+[q[2]-q[1]])
    B=np.nanpercentile(np.array(B,float),[2.5,97.5],axis=0); stat=lambda D:mn(D,c[2])-mn(D,c[1]); s0=stat(D)/mn(D,far); K=chol(list(sp)); L=(lambda w,U:U*np.sqrt(np.clip(w,0,None)))(*np.linalg.eigh(V)); vt=max(mn(D,far)/2,1e-6); z=rng.standard_normal((nb,len(sp)))@K.T; z=z/z.std(1,keepdims=True)*np.sqrt(vt)+rng.standard_normal((nb,len(sp)))@L.T; DZ=d(z); tr=stat(DZ)/mn(DZ,far); pt=(1+(tr>=s0-1e-12).sum())/(nb+1)
    gg=pd.DataFrame(dict(g=g,f=f,food=food)).drop_duplicates(['g']); ps=[]; gi=gg.g.values; gfam=gg.f.values; gfo=gg.food.values.copy(); idx={x:q for q,x in enumerate(gi)}; gx=np.array([idx[x] for x in g])
    for _ in range(nb):
        q=gfo.copy()
        for x in set(gfam): m=np.where(gfam==x)[0]; q[m]=gfo[rng.permutation(m)]
        e2=q[gx][i]!=q[gx][j]; a,b=(lv==1)&e2,(lv==1)&~e2; ps.append((mn(D,a)-mn(D,b))/mn(D,far))
    pp=(1+(np.array(ps)>=s0-1e-12).sum())/(nb+1)
    if show: print('%-40s %3d species %2d genera, pairs %s\n   same genus %.2f [%.2f, %.2f] | same family: same feeding %.2f [%.2f, %.2f], other feeding %.2f [%.2f, %.2f] | difference %+.2f [%.2f, %.2f], on the tree %.2f, P tree %.4f, P genera %.4f'%(lab,len(sp),len(u),n,o[0],*B[:,0],o[1],*B[:,1],o[2],*B[:,2],s0,*B[:,3],tr.mean(),pt,pp))
    return dict(axis=lab,species=len(sp),genus=o[0],g_lo=B[0,0],g_hi=B[1,0],same=o[1],s_lo=B[0,1],s_hi=B[1,1],other=o[2],o_lo=B[0,2],o_hi=B[1,2],diff=s0,P=max(pt,pp),n0=n[0],n1=n[1],n2=n[2])
out=[]; print('\n## A, B height, nets'); N=pairs_of(effects(H,'up')); out.append(study(*N,'height, nets')); print('each family (full mark = mean of all pairs in the family)'); [study(*N,'  '+f+', nets',families=[f]) for f in('Phyllostomidae','Pteropodidae')]
yy='up' if 'up' in R else 'y' if 'y' in R else 'post'; nn=[c for c in('n','n_all','passes') if c in R]; R['world']='mic'; Q=R[R[nn[0]]>=10] if nn else R; print('\n## height, recordings (%s)'%yy); M=pairs_of(effects(Q,yy)); out.append(study(*M,'height, recordings')); study(*M,'  Vespertilionidae, recordings',families=['Vespertilionidae'])
print('\n## B body, world'); X['pitch']=ns['resid'](lg('peak_frequency_khz')); X['length']=lg('call_duration_ms').where(lambda x:x>np.log(.5)); Z0.update(pitch=zero('peak_frequency_khz')[0],length=zero('call_duration_ms')[0]); CFf=['Rhinolophidae','Hipposideridae','Rhinonycteridae']
T_={}
for c in('ratio','aspect','loading','pitch','length','mass'):
    x=X[c].dropna(); x=x[fam.reindex(x.index).notna()&fg.reindex(x.index).notna()]; 
    if c in('pitch','length'): x=x[~fam.reindex(x.index).isin(CFf+['Pteropodidae'])&(fg.reindex(x.index)!='flutter')]
    T_[c]=study(list(x.index),x.values,np.eye(len(x))*Z0[c]/2,np.zeros(len(x)),c); out.append(T_[c])
pd.DataFrame([x for x in out if x]).to_csv('results/shift.csv',index=False)
P={'height':out[0]['P'],'hand':T_['ratio']['P'],'wing':min(1,2*min(T_['aspect']['P'],T_['loading']['P'])),'voice':min(1,2*min(T_['pitch']['P'],T_['length']['P']))}; k=sorted(P,key=P.get); m=0; print('\nHolm (wing and voice: twice the smaller of two)')
for r,x in enumerate(k): m=max(m,min(1,P[x]*(4-r))); print('  %-7s P %.4f Holm %.4f'%(x,P[x],m))
