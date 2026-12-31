import roles as r
v=r.panel(mode='bones')
for j in v.forest.unique():r.fit(v[v.forest!=j],'bones',omit=j)
for j in v.bat.unique():r.fit(v[v.bat!=j],'bones',omit=j)
r.fit(v,'same_panel',perm=999)
b=r.pd.DataFrame(r.out,columns='case rank_source omit tree term role forests species pairs comparisons beta shuffle'.split())
b=b[b.term.isin(['combo','bone_combo'])&b.role.eq('lower_plus_upper')]
b.to_csv('bones.csv',index=False)
print(b.groupby(['case','term']).beta.agg(['min','max']))
print(b.nsmallest(3,'beta'));print(b.tail(1))
