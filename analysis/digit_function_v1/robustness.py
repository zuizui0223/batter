exec(open('digits.py').read().split('for y in [')[0])
r=pd.read_csv('capture.csv')
w=z.dropna(subset='capture').copy()
print(w.family.value_counts(),r.forest.nunique(),len(r),set(r.bat)-set(w.index))
assert np.allclose(r.groupby('bat').upper.mean().loc[w.index],w.capture)
print(w[['III','V','FA','ratio','voice_low']].corr().round(2))
print(w.groupby(pd.qcut(w.ratio,4,labels=False))[['capture','ratio','voice_low']].mean())
print('overlap',w.above.count(),w.food_height.count(),w.acoustic.count())
for name,d in [('all',w),('phyllo',w[w.family=='Phyllostomidae']),('lowplant',w[w.plant_share<=10]),('plant',w[w.plant_share>=80]),('direct',w[w.direct==1])]:
 for mod,xs in [('separate',['mass','FA','III','V','voice_low']),('ratio',['mass','FA','ratio','voice_low']),('third',['mass','FA','III']),('fifth',['mass','FA','V']),('only',['mass','FA','ratio'])]:
  fit(d,'capture',name+'_'+mod,xs)
a=pd.DataFrame(out,columns='axis model n tree term b p'.split()).groupby(['model','n','term'])[['b','p']].median().reset_index()
a.to_csv('groups.csv',index=False);print(a[~a.term.isin(['mass','FA'])].round(4).to_string(index=False))
out=[]
for label,vec in [('forest',r.forest.unique()),('species',w.index),('genus',w.index.str.split('_').str[0].unique())]:
 for v in vec:
  u=w.copy()
  if label=='forest':u['capture']=r[r.forest!=v].groupby('bat').upper.mean()
  if label=='species':u=u.drop(v)
  if label=='genus':u=u[u.index.str.split('_').str[0]!=v]
  fit(u,'capture',label+' '+v,['mass','FA','III','V','voice_low'])
a=pd.DataFrame(out,columns='axis model n tree term b p'.split()).groupby(['model','n','term'])[['b','p']].median().reset_index()
a['block']=a.model.str.split().str[0];a.to_csv('drop.csv',index=False)
print(a[a.term.isin(['III','V'])].groupby(['block','term']).agg({'b':['min','max'],'p':'max'}))
