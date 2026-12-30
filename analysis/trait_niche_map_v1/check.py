"""python3 check.py : does the split (calls - climate, finger ratio - food and forest height) hold? (added after the result)"""
import sys; src=open('run.py').read().split("if __name__=='__main__':")[0]; exec(src)
U['lat']=br_(lambda q:q.lat.mean()); U['lon']=pd.Series({k:c.loc[v,'lon'].mean() for k,v in R.items() if len(v)>=5}); U['genus']=[k.split('_')[0] for k in U.index]; N_['wet']=N_.rain; U['wet']=N_.rain
def pool(Q,a,b,by=('family',),mn=8):
    n=w=0; o={}
    for f,q in Q.dropna(subset=[a,b]).groupby(list(by)):
        if len(q)<mn or q[a].nunique()<3 or q[b].nunique()<3: continue
        r=float(rkz(q[a].values)@rkz(q[b].values)); n+=(len(q)-3)*np.arctanh(np.clip(r,-.999,.999)); w+=len(q)-3; o['/'.join(map(str,f))]=(round(r,2),len(q))
    return (np.tanh(n/w) if w else np.nan),o
def pv(Q,a,b,by=('family',),mn=8,B=1999,tree=True):
    Q=Q.dropna(subset=[a,b]); ob=pool(Q,a,b,by,mn)[0]; g=np.random.default_rng(2); K_=cm.cov_of(np.array([back.get(k,k) for k in Q.index],dtype=object)); Lc=np.linalg.cholesky(K_+1e-6*np.eye(len(Q))); z=[]; W=Q.copy()
    for _ in range(B): W[a]=Lc@g.standard_normal(len(Q)); z.append(pool(W,a,b,by,mn)[0])
    return ob,(1+(np.abs(z)>=abs(ob)).sum())/(B+1)
print('\n1. calls and rain by family'); print(pool(U,'voice_low','wet')); print('   finger ratio and rain by family',pool(U,'finger','wet')[1])
print('2. leave one family out:',{f:round(pool(U[U.family!=f],'voice_low','wet')[0],2) for f in pool(U,'voice_low','wet')[1]})
U['zone']=np.where(U.lat.abs()<23.5,'tropics','outside'); U['part']=np.where(U.lon<-30,'Americas',np.where(U.lon<60,'Europe-Africa','Asia-Pacific'))
for by in(('family','zone'),('family','part'),('family','part','zone')): r,p=pv(U,'voice_low','wet',by,6,499); print('3. within',by,'rho %.2f P tree %.3f'%(r,p),pool(U,'voice_low','wet',by,6)[1])
r,p=pv(U,'voice_low','wet',('genus',),4,999); print('4. within genus rho %.2f P tree %.4f genera %d'%(r,p,len(pool(U,'voice_low','wet',('genus',),4)[1])))
S=U.dropna(subset=['voice_low','finger','wet']); print('\n5. the same species (calls, finger, climate):',len(S),'| calls-rain %.2f P %.4f'%pv(S,'voice_low','wet'),'| finger-rain %.2f P %.4f'%pv(S,'finger','wet'),'| calls-finger %.2f'%pool(S,'voice_low','finger')[0])
g=np.random.default_rng(3); G=S.genus.unique(); z=[]
for _ in range(1999):
    q=pd.concat([S[S.genus==x] for x in g.choice(G,len(G))]); z.append(abs(pool(q,'voice_low','wet')[0])-abs(pool(q,'finger','wet')[0]))
print('   |calls| - |finger| on rain, genus bootstrap 95%%: %.2f [%.2f, %.2f]'%(abs(pool(S,'voice_low','wet')[0])-abs(pool(S,'finger','wet')[0]),*np.quantile(z,[.025,.975])))
def placerho(tr,keys,ax='in_forest'):
    st,mn=strata(ax); n=w=0; m=0
    for ks,y in st:
        q=pd.DataFrame(dict(y=y,x=U[tr].reindex(ks).values,k=ks)); q=q[q.k.isin(keys)].dropna()
        if len(q)<4 or q.x.nunique()<3: continue
        r=float(rkz(q.x.values)@rkz(q.y.values)); ww=max(len(q)-3,1); n+=ww*np.arctanh(np.clip(r,-.999,.999)); w+=ww; m+=1
    return round(float(np.tanh(n/w)),2),m
Hk=set(U.dropna(subset=['voice_low','finger']).index); print('6. in the forest, the same species: calls',placerho('voice_low',Hk),'finger',placerho('finger',Hk),'| above canopy: calls',placerho('voice_low',Hk,'above_canopy'),'finger',placerho('finger',Hk,'above_canopy'))
F=U.assign(food=N_.food_height).dropna(subset=['food','finger']); print('7. species with food height: finger-food %.2f, finger-rain %.2f, food-rain %.2f (n %d)'%(pool(F,'finger','food')[0],pool(F,'finger','wet')[0],pool(F,'food','wet')[0],len(F)))
for nm,k in(('warm winter',-N_.cold_winter),('season',N_.season)): U['q']=k; print('8. calls and',nm,'%.2f P %.4f'%pv(U,'voice_low','q',B=999),'| tropics only %.2f'%pool(U[U.zone=='tropics'],'voice_low','q')[0])
print('9. rain, tropics only %.2f P %.4f'%pv(U[U.zone=='tropics'],'voice_low','wet',B=999),'n',U[U.zone=='tropics'].voice_low.notna().sum(),'| outside %.2f P %.4f'%pv(U[U.zone!='tropics'],'voice_low','wet',B=999))
