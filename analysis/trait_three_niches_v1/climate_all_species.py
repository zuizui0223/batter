"""python3 climate_all_species.py : does range climate explain height in the forest? all American species with a range map (2026-12-30; needs inputs from ../fruit_bat_3d_niche_v1/fetch.sh)"""
import os,sys; W=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../fruit_bat_3d_niche_v1'); sys.path.insert(0,W); os.chdir(W); from data import *
fam=pd.read_csv(DB+'species.csv.gz').set_index('accepted_key').family; A=S0[(S0.method=='capture')&(S0.n>=1)].copy(); R={}
for i in c.index:
    for q in str(L.get(i,'')).replace(';',' ').split():
        k=s.get(int(q))
        if k is not None: R.setdefault(k,[]).append(i)
R={k:v for k,v in R.items() if len(v)>=5}; cl=pd.DataFrame({k:(c.temp[v].mean(),np.log(c.rain[v]+1).mean(),c.temp[v].std(),c.lat[v].abs().mean()) for k,v in R.items()},index=['temp','rain','sdt','lat']).T
sites=pd.read_csv(DB+'sites.csv.gz').drop_duplicates('site_id').set_index('site_id'); A['lon_']=A.landscape_id.map(sites.lon); A=A[A.lon_.lt(-30)&A.key.isin(cl.index)]; 
for q in cl: A[q]=A.key.map(cl[q])
A['finger']=A.bone; A['fg']=A.key.map(t.foraging_group); A['fruit']=A.key.map(t.diet_fruit_pct); A['inv_']=A.key.map(t.diet_invertebrate_pct); A=A[A.groupby('landscape_id').key.transform('size')>=3]
print('all: rows',len(A),'species',A.key.nunique(),'forests',A.landscape_id.nunique(),A.drop_duplicates('key').family.value_counts().to_dict())
def ev(d,sets,name):
    d=d.reset_index(drop=True); fi=pd.factorize(d.landscape_id)[0]; si=pd.factorize(d.key)[0]; y=d.y.to_numpy(float); v=d.v.to_numpy(float); v0=M.fit(y,v,fi,si)[0]; O=[]
    for nm,cols in sets.items():
        X=[np.ones(len(d))]
        for q in cols:
            if q=='fg': X+= [ (d.fg==g).astype(float).values for g in sorted(d.fg.unique())[1:]]
            else: x=d[q].astype(float); X.append(((x-x.mean())/x.std()).values)
        X=np.column_stack(X); v1=M.fit(y,v,fi,si,X)[0]; e0=e=0;b=n=0
        for f in range(fi.max()+1):
            m=fi!=f; i=np.where(~m)[0]
            if len(i)<3: continue
            q=M.fit(y[m],v[m],pd.factorize(fi[m])[0],pd.factorize(si[m])[0],X[m])[0]; V=q[0]*(fi[m][:,None]==fi[m])+q[1]*(si[m][:,None]==si[m])+np.diag(q[2]+v[m]); Wi=np.linalg.inv(V); be=np.linalg.pinv(X[m].T@Wi@X[m])@(X[m].T@Wi@y[m]); p=X[i]@be; w=1/(v[i]+.5); w/=w.sum(); a0=(w*(y[i]-(w*y[i]).sum())**2).sum(); a1=(w*(y[i]-(w*y[i]).sum()-p+(w*p).sum())**2).sum(); e0+=a0;e+=a1;b+=a1<a0;n+=1
        O.append((nm,len(cols),1-v1[1]/v0[1],1-e/e0,f'{b}/{n}'))
    print(name,'rows',len(d),'species',d.key.nunique(),'forests',d.landscape_id.nunique(),'species share %.2f'%(v0[1]/(v0[1]+v0[2]))); print(pd.DataFrame(O,columns=['predictor','k','species_var_removed','held_forest_error_removed','better']).round(3).to_string())
ev(A,{'climate (temp,rain)':['temp','rain'],'temp':['temp'],'rain':['rain'],'climate+breadth':['temp','rain','sdt']},'ALL Americas')
B=A.dropna(subset=['finger','mass','fg','fruit','inv_']); S_={'climate':['temp','rain'],'mass':['mass'],'finger':['finger'],'foraging group':['fg'],'diet % (fruit, invertebrates)':['fruit','inv_'],'finger+foraging':['finger','fg'],'all food/body + climate':['finger','fg','temp','rain']}
ev(B,S_,'complete traits'); ev(B[B.family=='Phyllostomidae'],S_,'Phyllostomidae')
