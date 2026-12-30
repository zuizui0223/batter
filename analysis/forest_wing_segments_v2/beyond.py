exec(open('model.py').read().split("for method in ['capture'")[0])
u,w=panel('capture','main')
u['capture']=u.upper
for x in terms[:-1]:
 fit(u,'capture','beyond_total',['mass','FA','voice_low','H','MX','ratio',x])
f=pd.DataFrame(out,columns='axis model n tree term b p'.split())
a=f[f.term.isin(terms[:-1])].groupby('term').agg(b=('b','median'),p=('p','median'))
a['q']=false_discovery_control(a.p)
print(a);a.to_csv('beyond.csv')
