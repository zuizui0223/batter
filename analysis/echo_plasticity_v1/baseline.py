from plastic import *
from scipy.stats import false_discovery_control
summary=[]
def recap(name,d):
 d=d.dropna(subset=['guild']).reset_index(drop=True)
 h=makepairs(d);p=h.gapA.values;q=h.gapB.values
 k=h.bat1+'|'+h.bat2+'|'+h.method
 tie=np.isclose(p*q,0,atol=1e-14)
 h['reverse']=np.where(tie,np.nan,(p*q<0)*1.)
 h['magnitude']=abs(abs(p)-abs(q))
 u=h.groupby(k)[['reverse','magnitude']].mean()
 summary.append([name,len(set(h.forestA)|set(h.forestB)),len(set(h.bat1)|set(h.bat2)),len(u),len(h),sum(tie),int(h.reverse.sum()),u.reverse.mean(),u.magnitude.mean()])
recap('all_DB',c)
recap('matched',panel())
recap('strict',panel(mode='strict'))
recap('bones',panel(mode='bones'))
recap('n10',panel(cut=10))
pd.DataFrame(summary,columns='label forests species pairs comparisons ties reversed pair_rate mean_change'.split()).to_csv('baseline.csv',index=False)
r=pd.read_csv('pair_tests.csv').query('label=="main" and term=="combo"').copy()
r['q4']=false_discovery_control(r.shuffle)
r.to_csv('multiplicity.csv',index=False)
os.environ['REGION']='1'
os.environ['SEGMENTS']='1'
d=panel(mode='bones')
for i in d.forest.unique():pairs(panel(omit=i,mode='bones'),'drop',omit=i)
for i in d.bat.unique():pairs(d[d.bat!=i],'sp',omit=i)
pairs(d,'bones',perm=1999)
pairs(panel(mode='bones',cut=10),'n10',perm=999)
pairs(d[~d.forest.isin(['Thayatal','Bavarian','Aargau'])],'nonEU',perm=999)
b=pd.DataFrame(P,columns='label metric omit endpoint term forests species pairs comparisons pair_mean raw_mean beta shuffle sd'.split()).query('term=="bone_combo"')
b.to_csv('bone_check.csv',index=False)
print(b[b.label.isin(['bones','n10','nonEU'])][['label','endpoint','pairs','beta','shuffle']])
print(b.groupby(['label','endpoint']).beta.agg(['min','max']).loc[['drop','sp']])
