"""python3 region.py : bats against birds inside each Old World region (added after the result)"""
import pandas as pd,numpy as np
src=open('birds.py').read().split("out=[]\nfor nm,d in")[0]; exec(src)
sp=pd.read_csv('results/species.csv'); key=[c for c in sp.columns if sp[c].astype(str).str.contains('_').mean()>.8][0]; print('species.csv columns',list(sp.columns),'key',key)
s=table(X); bat=s[(s.group=='bat')&(s.world=='Old')].merge(sp[[key,'realm']].rename(columns={key:'consumer'}),on='consumer',how='left') if 'realm' in sp else None
if bat is not None: print(bat.realm.value_counts(dropna=False).to_string())
bi=X[(X.group=='bird')&(X.world=='Old')].groupby(['region','consumer']).value.mean().reset_index(); print(bi.groupby('region').value.agg(n='size',low=lambda v:(v<T10).mean(),q10=lambda v:np.exp(v.quantile(.1)),median=lambda v:np.exp(v.median()),sd='std').round(2).to_string())
print('\nregion of the bat rows from the country of the study')
o=X[(X.group=='bat')&(X.world=='Old')].copy(); p=o.unit.astype(str).str.split('|').str[1].fillna('')
AF=('Madagascar','Magagascar','Mauritius','Ghana','South Africa','Benin','Tanzania','Zambia','Comoro','Kenya','Burkina'); AU=('Australia','Papua','Solomon','New Caledonia','Vanuatu'); OC=('Samoa','American Samoa','Fiji','Cook','Tonga','Palau','Federated','Marianas','Guam')
o['reg']=['Afrotropic' if x.startswith(AF) else 'Australasia' if x.startswith(AU) else 'Oceania' if x.startswith(OC) else 'Indomalayan' for x in p]
print(o.groupby('reg',dropna=False).agg(rows=('value','size'),species=('consumer','nunique'),studies=('study','nunique')).to_string())
B=o.dropna(subset=['reg']).groupby(['reg','consumer']).value.mean().reset_index().rename(columns={'reg':'region'}).assign(bat=1); A=pd.concat([B,bi.assign(bat=0)]); A['low']=A.value<T10
print(A.groupby(['region','bat']).agg(species=('low','size'),low=('low','mean'),sd=('value','std'),q10=('value',lambda v:np.exp(v.quantile(.1)))).round(2).to_string())
def ex(A):
    """bats under 10 m expected if they were a random draw of the birds and bats of their region"""
    g=np.random.default_rng(5); ob=A[A.bat==1].low.sum(); z=np.zeros(99999)
    for r,q in A.groupby('region'):
        n,k,N=int(q.bat.sum()),int(q.low.sum()),len(q)
        if n and k: z+=g.hypergeometric(k,N-k,n,99999)
    e=sum(q[q.bat==1].shape[0]*q[q.bat==0].low.mean() for _,q in A.groupby('region') if (q.bat==0).any() and (q.bat==1).any()); return int(ob),round(e,2),round((1+(z<=ob).sum())/1e5,4)
for nm,a in(('all four regions',A),('without Oceania',A[A.region!='Oceania']),('Africa + Australasia only',A[A.region.isin(['Afrotropic','Australasia'])]),('Indomalayan only',A[A.region=='Indomalayan']),('without the largest bird study in each region',None)):
    if a is None:
        d=X[(X.group=='bird')&(X.world=='Old')]; big=d.groupby(['region','study']).consumer.nunique().groupby('region').idxmax(); d=d[~d.study.isin([b[1] for b in big])]; z=d.groupby(['region','consumer']).value.mean().reset_index().assign(bat=0); z['low']=z.value<T10; print('  left without the largest:',z.groupby('region').low.agg(['size','mean']).round(2).to_dict('index')); a=pd.concat([A[A.bat==1],z])
    print(nm,'| bats under 10 m seen, expected at the bird share, one-sided P:',ex(a))
nw=s[s.world=='New']; print('New World share under 10 m: bats %.2f birds %.2f'%((nw[nw.group=='bat'].value<T10).mean(),(nw[nw.group=='bird'].value<T10).mean()))
print('New World low-plant bats, genera:',nw[(nw.group=='bat')&(nw.value<T10)].consumer.str.split('_').str[0].value_counts().to_dict())
