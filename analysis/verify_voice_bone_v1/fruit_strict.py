"""python3 fruit_strict.py : B4 on the common scale (one correlation per forest, trait shuffled over species, trait evolved on the tree), and stricter phylogenetic settings."""
import io,contextlib; buf=io.StringIO()
with contextlib.redirect_stdout(buf): exec(open('fruit.py').read())
T5=TF[TF.n>=5].tree; T10=TF[TF.n>=10].tree; Q=PH[PH.guild=='fruit'].copy(); R=[]
def add(nm,d,x,**k): r=synth(d,x,n=9999,**k); R.append(dict(test=nm,**{q:r.get(q) for q in('k','species','positive','rho','lo','hi','p_shuffle','p_tree')}))
Q['tree']=Q.taxon_key.map(T5); Q['tree10']=Q.taxon_key.map(T10); add('fruit-eaters, tree fruit',Q,'tree'); add('10+ diet records',Q,'tree10'); add('without Carollia and Rhinophylla',Q[~Q.taxon_key.str.startswith(('carollia','rhinophylla'))],'tree'); add('same rows, bone',Q[Q.tree.notna()],'bone')
# diet from other countries only: position forest and diet study never share a country
ct=dict(Amana='Brazil',BDFFP='Brazil',Belem='Brazil',Caparu='Colombia',Carlos_Botelho='Brazil',Catuaba='Brazil',Dzibilchaltun='Mexico',Guacharacal='Colombia',Guaribas_SEMA3='Brazil',Madre_Selva='Peru',Mocoa='Colombia',MorroSaoPedro='Brazil',Paracou='French Guiana',Paranapiacaba='Brazil',PedrasGrandes='Brazil',Pinkaiti='Brazil',RioDoce='Brazil',Rio_Itaya='Peru',SaltoMorato='Brazil',Tolima='Colombia',Iwokrama='Guyana',Pakitza='Peru',San_Rafael='Peru',Yurubi='Venezuela',BCI='Panama',Morro_do_Elefante='Brazil'); print(sorted(f0.country.unique()))
Q['out']=np.nan
for l,c in ct.items():
    o=a[a.country!=c].groupby('sp').form.agg(n='size',tree=lambda s:(s=='Tree').mean()); o=o[o.n>=5].tree; k=Q.landscape_id==l; Q.loc[k,'out']=Q.taxon_key[k].map(o)
F=[(l,h.out.values,h.q.values) for (l,_),h in Q.dropna(subset=['out']).groupby(['landscape_id','panel_id']) if len(h)>=4 and np.ptp(h.q.values)>0 and h.out.nunique()>1]; zz=np.array([np.arctanh(np.clip(np.corrcoef(rankdata(x),rankdata(q))[0,1],-.97,.97)) for _,x,q in F]); w=np.array([max(len(x)-3,1) for _,x,_ in F],float); S=sorted(Q.dropna(subset=['out']).taxon_key.unique()); mm=(zz*w).sum()/w.sum()
G2=Q.dropna(subset=['out']); nu=[]
for _ in range(4999):
    p=dict(zip(S,rng.permutation(S))); mean=G2.groupby('taxon_key').out.mean(); t=0
    for (l,_),h in G2.groupby(['landscape_id','panel_id']):
        if len(h)>=4 and np.ptp(h.q.values)>0: v=rankdata([mean[p[k]] for k in h.taxon_key]); t+=max(len(h)-3,1)*(np.arctanh(np.clip(np.corrcoef(v,rankdata(h.q))[0,1],-.97,.97)) if np.ptp(v)>0 else 0)
    nu.append(t/w.sum())
R.append(dict(test='diet studied in other countries only',k=len({l for l,_,_ in F}),species=len(S),positive=int((zz>0).sum()),rho=np.tanh(mm),p_shuffle=(1+(abs(np.array(nu))>=abs(mm)).sum())/5000))
R=pd.DataFrame(R); R.to_csv('results/fruit_scale.csv',index=False); print(R.round(4).to_string())
# full phylogenetic weight (lambda 1) and drop-one genus
d=E; Kx=np.array(d.index); CC=cm.cov_of(Kx); CC=CC/np.diag(CC).mean(); yy=d['mean'].values; ms_=d['size'].values.astype(float); X1=np.c_[np.ones(len(Kx)),z(d.tree.values)]
for lam in(1.,.9,.5,0.):
    best=None
    for s2 in np.geomspace(1e-4,.5,120):
        V=s2*(lam*CC+(1-lam)*np.eye(len(Kx)))+np.diag(wv/ms_); L_=np.linalg.cholesky(V); A_=np.linalg.solve(L_,X1); e_=np.linalg.solve(L_,yy); B_,*_=np.linalg.lstsq(A_,e_,rcond=None); r_=e_-A_@B_; ll=-.5*r_@r_-np.log(np.diag(L_)).sum()
        if best is None or ll>best[0]: best=(ll,B_[1],np.sqrt(np.linalg.inv(A_.T@A_)[1,1]))
    print('lambda',lam,'b',round(best[1],3),'P',round(2*Tt.sf(abs(best[1]/best[2]),len(Kx)-2),4),'ll',round(best[0],2))
gn=np.array([k.split('_')[0] for k in Kx])
for q in np.unique(gn): r=fit(E[gn!=q],['tree']); print('without',q,(gn==q).sum(),r[0]['tree'])
