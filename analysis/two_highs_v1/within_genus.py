"""python3 within_genus.py : is the finger ratio pattern between genera or inside them? (added after the result, prompted by #181 and #186)"""
import os; HERE4=os.path.dirname(os.path.abspath(__file__)); src=open(os.path.join(HERE4,'run.py')).read().split("pd.set_option('display.width',250); print({p:")[0].replace('os.path.dirname(os.path.abspath(__file__))','HERE4',1); exec(src)
AL=pd.concat([A.assign(place='A'),B.assign(place='B'),C.assign(place='C')],ignore_index=True); AL['region']=AL.place+' '+AL.region; AL['genus']=AL.key.str.split('_').str[0]; AL['family']=AL.key.map(fam_); AL['f']=AL.key.map(TT.finger); AL=AL.dropna(subset=['f']); AL['ry']=AL.groupby('region').y.rank(pct=True); sdf=AL.drop_duplicates('key').f.std(); AL['f']/=sdf
def slope(d,grp,B=9999,seed=1):
    """slope of within-place height rank on the finger ratio, using only contrasts inside place x grp; null: shuffle species values inside grp"""
    d=d[d.groupby(['region',grp]).key.transform('size')>=2]; 
    if d.key.nunique()<5: return None
    g=pd.factorize(d.region+'|'+d[grp].astype(str))[0]; k=g.max()+1; n=np.bincount(g); c_=lambda M:M-(np.array([np.bincount(g,m,k) for m in np.atleast_2d(M)])/n)[:,g]
    si,sk=pd.factorize(d.key); fv=d.drop_duplicates('key').set_index('key').f[sk].values; sg=pd.factorize(d.drop_duplicates('key').set_index('key')[grp][sk])[0]; y=c_(d.ry.values)[0]; st=lambda F:(lambda X:(X@y)/np.maximum((X**2).sum(1),1e-9))(c_(F[:,si])); rn=np.random.default_rng(seed); Z=np.empty((B,len(sk)))
    for b in range(B): 
        p=np.arange(len(sk))
        for q in range(sg.max()+1): j=np.where(sg==q)[0]; p[j]=rn.permutation(j)
        Z[b]=fv[p]
    o=st(fv[None])[0]; z=np.concatenate([st(Z[i:i+1000]) for i in range(0,B,1000)]); r_=[]
    for a in range(k):
        x=c_(fv[None][:,si])[0]
        if (g==a).sum()>=2 and np.ptp(x[g==a])>0: r_.append((x[g==a]@y[g==a])>0)
    return dict(slope=o,P=(1+(np.abs(z)>=abs(o)-1e-12).sum())/(B+1),species=len(sk),groups=k,positive=f'{sum(r_)}/{len(r_)}')
O=[]
for nm,d in(('all',AL),('A nets, leaf-nosed',AL[AL.place=='A']),('B recordings inside',AL[AL.place=='B']),('C above canopy',AL[AL.place=='C']),('insect-eaters B+C',AL[AL.place!='A'])):
    AL['one']='x'; d=d.assign(one='x')
    for grp in('one','family','genus'):
        r=slope(d,grp); 
        if r: O.append(dict(sample=nm,compared_within={'one':'place','family':'family','genus':'genus'}[grp],**r))
for g_ in('myotis','artibeus','dermanura','carollia','sturnira','lophostoma','pipistrellus','nyctalus','plecotus','eptesicus'):
    d=AL[AL.genus==g_].assign(one='x'); r=slope(d,'one') if d.key.nunique()>=5 else None
    if r: O.append(dict(sample=g_,compared_within='genus',**r))
O=pd.DataFrame(O); print(O.round(4).to_string()); O.to_csv(RES+'/within_genus.csv',index=False)
b=AL.groupby(['region','genus']).agg(f=('f','mean'),ry=('ry','mean')).reset_index(); q=b[b.groupby('region').genus.transform('size')>=3]; q=q.assign(x=q.f-q.groupby('region').f.transform('mean'),y=q.ry-q.groupby('region').ry.transform('mean')); print('between genera: slope %.3f, places positive %d of %d'%((q.x@q.y)/(q.x@q.x),(q.groupby('region').apply(lambda h:h.x@h.y)>0).sum(),q.region.nunique()))
