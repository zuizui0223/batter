exec(open('model.py').read().split("for method in ['capture'")[0].replace('for i,key in enumerate(xs,1):','for i,key in enumerate(xs,1):\n   if key not in terms:continue'))
b,w=panel('capture','main')
ctrl=['mass','FA','voice_low','H','MX']
for name,u in [('prior10',panel('capture','legacy')[0].loc[old.bat[old.bat.isin(pd.read_csv('lengths.csv').key)].unique()]),('all6',b),('all6_duration',panel('capture','duration')[0]),('all6_strict',panel('capture','strict')[0]),('all6_noMol',panel('capture','noMol')[0])]:
 u=u.copy();u['capture']=u.upper
 if name=='prior10':
  for x in terms:fit(u,'capture',name,['mass','FA','voice_low','MX',x])
 else:fit(u,'capture',name,ctrl+(['voice_long'] if name=='all6_duration' else [])+cols)
for tag,ls in [('forest',w.forest.unique()),('species',b.index)]:
 for x in ls:
  u=panel('capture','dropF_'+x)[0] if tag=='forest' else b.drop(x)
  u=u.copy();u['capture']=u.upper
  for j in range(3):fit(u,'capture',tag+'_'+x,ctrl+[cols[j],cols[j+3]])
f=pd.DataFrame(out,columns='axis model n tree term b p'.split())
a=f.groupby(['model','term']).agg(n=('n','min'),b=('b','median'),p=('p','median')).reset_index()
ok=a.model.eq('all6');a.loc[ok,'q']=false_discovery_control(a.loc[ok,'p'])
a.to_csv('additional.csv',index=False)
print(a[ok|((a.model=='prior10') & a.term.isin(['ratio','MC']))])
for k in ['forest','species']:print(a[a.model.str.startswith(k)].groupby('term').agg({'b':['min','max'],'p':'max'}))
