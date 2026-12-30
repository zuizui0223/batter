"""python3 bones.py : is the finger ratio - food height relation carried by a few species, a genus, plants or body size? (added after the result)"""
import io,contextlib; src=open('bats_only.py').read()
with contextlib.redirect_stdout(io.StringIO()): exec(src.split("for nm,D in(('all',s)")[0])
s['genus']=[k.split('_')[0] for k in s.index]; d=s.dropna(subset=['finger']).copy(); d['m']=np.exp(d.value).round(1); d['ratio']=np.exp(d.finger).round(3)
for f in('Pteropodidae','Phyllostomidae'): print('\n',f); print(d[d.family==f].sort_values('finger')[['ratio','m','plants']].assign(g=np.exp(d.mass).round(0)).to_string())
print('\n1. planned value again',rho(d,'finger'))
print('2. leave one genus out'); 
for f in('Pteropodidae','Phyllostomidae'):
    q=d[d.family==f]; z={g:round(float((rk(q[q.genus!=g].finger)*rk(q[q.genus!=g].value)).mean()),2) for g in q.genus.unique()}; print('  ',f,'min',min(z.items(),key=lambda x:x[1]),'max',max(z.items(),key=lambda x:x[1]))
print('3. genus means'); G=d.groupby(['family','genus']).agg(finger=('finger','mean'),value=('value','mean')).reset_index(); print({f:(round(float((rk(q.finger)*rk(q.value)).mean()),2),len(q)) for f,q in G.groupby('family')})
print('4. inside genera (both centred on the genus mean, genera with 2+ species)'); g=d[d.groupby('genus').finger.transform('size')>1]; x=g.finger-g.groupby('genus').finger.transform('mean'); y=g.value-g.groupby('genus').value.transform('mean'); r=np.corrcoef(x,y)[0,1]; R_=np.random.default_rng(4); gi=pd.factorize(g.genus)[0]; z=[]
for _ in range(9999): o=np.lexsort((R_.random(len(g)),gi)); b=np.argsort(gi,kind='stable'); v=np.empty(len(g)); v[b]=x.values[o]; z.append(np.corrcoef(v,y)[0,1])
print('   r %.2f P %.4f, %d species %d genera'%(r,(1+(np.abs(z)>=abs(r)).sum())/10000,len(g),g.genus.nunique()))
def partial(q,c):
    a,b=rk(q.finger),rk(q.value); C_=np.c_[np.ones(len(q)),np.column_stack([rk(q[k]) for k in c])]; f=lambda v:v-C_@np.linalg.lstsq(C_,v,rcond=None)[0]; return np.corrcoef(f(a),f(b))[0,1]
print('5. partial correlations'); 
for c in(['mass'],['plants'],['mass','plants'],['mass','loading','aspect']): print('  ',c,{f:(round(partial(q.dropna(subset=c),c),2),len(q.dropna(subset=c))) for f,q in d.groupby('family') if len(q.dropna(subset=c))>8+len(c)})
print('6. slope, ln m per 10%% of the ratio, family centred:'); q=d.copy(); X_=q.finger-q.groupby('family').finger.transform('mean'); Y=q.value-q.groupby('family').value.transform('mean'); 
for f,i in q.groupby('family').groups.items(): b=(X_[i]*Y[i]).sum()/(X_[i]**2).sum(); print('  ',f,'x%.2f per +10%%'%np.exp(b*np.log(1.1)))
t0=t.reindex(d.index); cols=[c for c in t.columns if 'digit' in c.lower() or 'finger' in c.lower() or 'source' in c.lower() or 'imput' in c.lower()]; print('7. trait columns',cols); print(t0[cols].groupby(d.family).agg(lambda v:v.nunique()).to_string()); print(np.exp(d.groupby('family').finger.quantile([0,.5,1])).unstack().round(3).to_string())
