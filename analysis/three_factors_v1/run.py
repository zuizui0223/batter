"""python3 run.py : see PLAN.md"""
import os,itertools,math; HERE5=os.path.dirname(os.path.abspath(__file__)); H4=os.path.join(HERE5,'../two_highs_v1'); src=open(os.path.join(H4,'run.py')).read().split("pd.set_option('display.width',250); print({p:")[0].replace('os.path.dirname(os.path.abspath(__file__))','H4',1); exec(src); IN=os.path.join(HERE5,'inputs/'); OUT_=os.path.join(HERE5,'results/'); pd.set_option('display.width',250)
br=pd.read_csv(IN+'forest_species_bridge.csv.gz').drop(columns=['region']); lg_=lambda p:np.log(p/(1-p))
# insect heights by order -> prey-height index
h_=pd.read_csv(IN+'insect_heights.csv.gz'); h_=h_[h_.layer.isin(['upper','lower'])].copy(); h_['order']=h_.order.replace({'Blattaria':'Blattodea','Psocoptera':'Psocodea','Isoptera':'Blattodea'}); has=set(h_[h_['rank']=='order'].project); h_=h_[(h_['rank']=='order')|~h_.project.isin(has)]
q=h_.groupby(['project','forest','protocol','order','layer'])['count'].sum().unstack('layer').fillna(0).reset_index(); q=q[['project','order','lower','upper']]; ex_=pd.read_csv(IN+'insect_layer_share.csv'); ex_=ex_[ex_.forest=='Bavarian'].assign(project='Bavarian',order=lambda d:d.order.replace({'Neuroptera_s_l':'Neuroptera'}))[['project','order','lower','upper']]; q=pd.concat([q,ex_]); q=q[q.lower+q.upper>=10]; q['l']=np.log((q.upper+.5)/(q.lower+.5)); oh=q.groupby(['order','project']).l.mean().groupby('order').agg(['mean','size']); print('insect orders: log upper/lower, projects'); print(oh.round(2).T.to_string())
dp=pd.read_csv(IN+'diet_order_profiles.csv.gz'); dp=dp[(dp.domain=='arthropod')&(dp.resolution=='order')].groupby(['accepted_key','prey_label','dataset']).study_equal_weight_share.mean().groupby(['accepted_key','prey_label']).mean().unstack().fillna(0); dp=dp.div(dp.sum(1),axis=0); kn=[o for o in dp.columns if o in oh.index]; cov=dp[kn].sum(1); prey=(dp[kn]*oh['mean'][kn]).sum(1)/cov; prey=prey[cov>=.5]; print('prey-height index: species',len(prey),'range',prey.describe().round(2)[['min','50%','max']].to_dict())
TR3=pd.DataFrame(dict(peak=TT.voice,dur=np.log(t.call_duration_ms.where(t.call_duration_ms>0)),ratio=TT.finger,mass=TT.mass)); g2=br.drop_duplicates('bat_key').set_index('bat_key'); TR3['stature']=np.log(g2.plant_height).reindex(TR3.index); TR3['prey']=prey.reindex(TR3.index)
BL=dict(detect=['peak','dur'],capture=['ratio','mass']); FR=br[(br.guild=='fruit')&(br.method=='capture')].rename(columns={'forest':'region','bat_key':'key'}).copy(); FR['y']=FR.log_rate_ratio; FR['v']=1/(FR.n*FR.upper_share+.5)+1/(FR.n*(1-FR.upper_share)+.5)
IB,IC=PL['B'].assign(region='in '+PL['B'].region),PL['C'].assign(region='above '+PL['C'].region); INS=pd.concat([IB,IC],ignore_index=True); INS['v']=1.
class Frame:
    def __init__(s,d,blocks):
        cols=sum(blocks.values(),[]); d=d[d.key.map(TR3[cols].notna().all(axis=1)).fillna(False).astype(bool)]; d=d[d.groupby('region').key.transform('size')>=2].reset_index(drop=True); s.d=d; s.blocks=blocks; s.si,s.sk=pd.factorize(d.key); s.fi=pd.factorize(d.region)[0]; w=1/(d.v+1); s.w=(w/w.groupby(s.fi).transform('mean')).values; Z=TR3[cols].reindex(s.sk); s.Z=((Z-Z.mean())/Z.std()).values.astype(float); s.ix={b:[cols.index(c) for c in cc] for b,cc in blocks.items()}; s.y=s.cen(d.y.values[:,None])[:,0]; s.tss=(s.w*s.y**2).sum()
        s.L=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in s.sk]))+1e-6*np.eye(len(s.sk)))
    def cen(s,M): k=s.fi.max()+1; W_=np.bincount(s.fi,s.w,k); return M-np.column_stack([np.bincount(s.fi,s.w*M[:,j],k)/W_ for j in range(M.shape[1])])[s.fi]
    def r2(s,Z,cols):
        if not cols: return 0.
        X=s.cen(Z[s.si][:,cols]); sw=np.sqrt(s.w)[:,None]; b,*_=np.linalg.lstsq(X*sw,s.y*sw[:,0],rcond=1e-8); return 1-(s.w*(s.y-X@b)**2).sum()/s.tss
    def nullZ(s,blk,kind,g):
        Z=s.Z.copy(); c=s.ix[blk]; n=len(s.sk)
        if kind=='shuffle': Z[:,c]=Z[g.permutation(n)][:,c]
        else:
            C=np.atleast_2d(np.corrcoef(s.Z[:,c].T)); Z[:,c]=(s.L@g.standard_normal((n,len(c))))@np.linalg.cholesky(C+1e-9*np.eye(len(c))).T
        return Z
    def add(s,blk,given,B=4999,seed=1):
        gi=sum([s.ix[b] for b in given],[]); o=s.r2(s.Z,gi+s.ix[blk])-s.r2(s.Z,gi); r={}
        for kind in('shuffle','tree'): g=np.random.default_rng(seed); z=[]; base=s.r2(s.Z,gi); z=np.array([s.r2(s.nullZ(blk,kind,g),gi+s.ix[blk])-base for _ in range(B)]); r[kind]=((1+(z>=o-1e-12).sum())/(B+1),z.mean(),np.quantile(z,.95))
        return dict(block=blk,after='+'.join(given),added=o,null_mean=max(r['shuffle'][1],r['tree'][1]),null95=max(r['shuffle'][2],r['tree'][2]),P_shuffle=r['shuffle'][0],P_tree=r['tree'][0],P=max(r['shuffle'][0],r['tree'][0]))
    def shapley(s):
        bs=list(s.blocks); out={}
        for b in bs:
            v=[]
            for p in itertools.permutations(bs): i=p.index(b); gi=sum([s.ix[x] for x in p[:i]],[]); v.append(s.r2(s.Z,gi+s.ix[b])-s.r2(s.Z,gi))
            out[b]=np.mean(v)
        return out,s.r2(s.Z,sum(s.ix.values(),[]))
def go(nm,d,blocks,B=4999):
    f=Frame(d,blocks); sh,full=f.shapley(); print(f"\n{nm}: rows {len(f.d)} species {len(f.sk)} places {f.fi.max()+1}; all blocks R2 {full:.3f}; shares "+', '.join(f'{k} {v:.3f}' for k,v in sh.items())); o=[]
    for b in blocks:
        o.append(f.add(b,[],B)); oth=[x for x in blocks if x!=b]; o.append(f.add(b,oth,B))
    o=pd.DataFrame(o).assign(sample=nm,species=len(f.sk),rows=len(f.d),places=f.fi.max()+1,full=full); o['shapley']=o.block.map(sh); print(o[['block','after','added','null_mean','null95','P_shuffle','P_tree','P']].round(4).to_string(),flush=True); return o
RF,RI=dict(resource=['stature']),dict(resource=['prey']); C_={'capture':BL['capture']}; D_={'detect':BL['detect']}; O=[]
O.append(go('fruit',FR,{**C_,**RF})); O.append(go('insect',INS,{**D_,**C_}))
pr=[O[0][(O[0].block=='capture')&(O[0].after!='')].P.iloc[0],O[0][(O[0].block=='resource')&(O[0].after!='')].P.iloc[0],O[1][(O[1].block=='detect')&(O[1].after!='')].P.iloc[0],O[1][(O[1].block=='capture')&(O[1].after!='')].P.iloc[0]]; pr=np.array(pr); i=pr.argsort(); hh=np.zeros(4); m=0
for a_,b_ in enumerate(i): m=max(m,min(1,pr[b_]*(4-a_))); hh[b_]=m
print('MAIN A, Holm: fruit capture|resource %.3f, fruit resource|capture %.3f, insect detect|capture %.3f, insect capture|detect %.3f'%tuple(hh))
O+= [go('fruit, resource only',FR,RF),go('fruit + voice',FR,{**D_,**C_,**RF},1999),go('insect + prey height',INS,{**D_,**C_,**RI},1999),go('insect inside forest',IB.assign(v=1.),{**D_,**C_},1999),go('insect above canopy',IC.assign(v=1.),{**D_,**C_},1999),go('insect, prey height only',INS,RI,1999)]
pd.concat(O).to_csv(OUT_+'A_between_species.csv',index=False)
# B same species, different forests
print('\n== B same species across forests'); rp=pd.read_csv(IN+'resource_potential_profiles.csv.gz'); rp=rp[(rp['mode']=='annual_unweighted')&(rp.fruit_position_factor==.8)&(rp.threshold=='absolute_10m')&rp.eligible.astype(bool)]; pick=lambda p:rp[rp.panel==p].drop_duplicates('forest').set_index('forest').upper_share_potential
FO=br.drop_duplicates('forest').set_index('forest')[['rh99','pgap','upper_pavd_share']]; FO['res15']=pick('presence_union_15km'); FO['res5']=pick('presence_union_5km'); print('forests with values',FO.notna().sum().to_dict())
def within(d,var,ctrl=(),B=9999,inter=None,seed=1):
    d=d.copy(); need=[var,*ctrl]; d=d[d.region.map(FO[need].notna().all(axis=1)).fillna(False).astype(bool)]
    if inter: d=d[d.key.map(TR3[inter].notna()).fillna(False).astype(bool)]
    while True:
        k=d.groupby('key').region.transform('nunique')>=2; e=d[k]
        if inter: e=e[e.groupby('region').key.transform('size')>=2]
        if len(e)==len(d): break
        d=e
    if d.region.nunique()<5: return None
    si,sk=pd.factorize(d.key); fi,fk=pd.factorize(d.region); w=(1/(d.v+1)).values; w=w/w.mean(); sw=np.sqrt(w)[:,None]; N=[(si[:,None]==np.arange(len(sk))).astype(float)]
    if inter: N.append((fi[:,None]==np.arange(len(fk))).astype(float))
    Fz=FO.loc[fk,need].apply(lambda x:(x-x.mean())/x.std()).values
    if len(ctrl): N.append(Fz[fi][:,1:])
    N=np.hstack(N)*sw; Q,_s,_=np.linalg.svd(N,full_matrices=False); Q=Q[:,_s>1e-8]; res=lambda A_:A_-Q@(Q.T@A_); y0=d.y.values[:,None]*sw; y=res(y0)[:,0]; tr_=None
    if inter: a=TR3[inter].reindex(sk); tr_=((a-a.mean())/a.std()).values[si]
    def st(z): X=z[fi]*(tr_ if inter else 1.); x=res(X[:,None]*sw)[:,0]; xx=x@x; b=x@y/xx if xx>1e-9 else 0; return b,(b*(x@y))/(y@y)
    b,r=st(Fz[:,0]); g=np.random.default_rng(seed); z=np.array([st(g.permutation(Fz[:,0])) for _ in range(B)]); lo=[]
    for f in range(len(fk)):
        m=fi!=f; NN=N[m]; U,S_,_=np.linalg.svd(NN,full_matrices=False); U=U[:,S_>1e-8]; X=(Fz[:,0][fi]*(tr_ if inter else 1.))[m][:,None]*sw[m]; x=(X-U@(U.T@X))[:,0]; yy=(y0[m]-U@(U.T@y0[m]))[:,0]; lo.append(x@yy/(x@x))
    return dict(predictor=var+(f' x {inter}' if inter else ''),held='+'.join(ctrl),rows=len(d),species=len(sk),forests=len(fk),slope=b,loo_min=min(lo),loo_max=max(lo),R2=r,null95=np.quantile(z[:,1],.95),P=(1+(np.abs(z[:,0]-z[:,0].mean())>=abs(b-z[:,0].mean())).sum())/(B+1))
W=[]; AC=br[(br.guild=='insect')&(br.method=='acoustic')&~br.forest.isin(['Greensboro','Nouragues','Bavarian'])].rename(columns={'forest':'region','bat_key':'key'}).copy(); AC['y']=AC.log_rate_ratio; AC['v']=1/(AC.n*AC.upper_share+.5)+1/(AC.n*(1-AC.upper_share)+.5)
for nm,d in(('fruit, nets',FR),('insect, recordings inside',AC)):
    for a in([('res15',()),('res15',('rh99','upper_pavd_share')),('res5',()),('res5',('rh99','upper_pavd_share'))] if nm[0]=='f' else [])+[('rh99',()),('pgap',()),('upper_pavd_share',())]:
        r=within(d,*a); 
        if r: W.append(dict(sample=nm,**r))
    for tr in('ratio','peak','mass'):
        for st_ in('pgap','rh99'):
            r=within(d,st_,inter=tr)
            if r: W.append(dict(sample=nm,**r))
W=pd.DataFrame(W); print(W.round(3).to_string()); W.to_csv(OUT_+'B_within_species.csv',index=False); p=W.P[:2].values; print('MAIN B Holm: res15 %.3f, res15 with structure %.3f'%(min(1,p[0]*(2 if p[0]<=p[1] else 1)) if p[0]<=p[1] else max(min(1,2*p[1]),p[0]),max(min(1,2*p[0]),p[1]) if p[0]<=p[1] else min(1,2*p[1])))
# how much variation is there to explain
for nm,d in(('fruit, nets',FR),('insect, recordings inside',AC)):
    d=d[d.groupby('region').key.transform('size')>=2]; th=M.fit(d.y.values,d.v.values,pd.factorize(d.region)[0],pd.factorize(d.key)[0])[0]; print(nm,'rows',len(d),'variance: forest %.2f species %.2f species x forest %.2f; species share of within-forest difference %.2f'%(th[0],th[1],th[2],th[1]/(th[1]+th[2])))
