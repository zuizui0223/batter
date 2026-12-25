"""python3 robust.py : influence checks for bone.py (joint model) and voice.py (above canopy)."""
src=open('bone.py').read().split("one=np.ones(len(K)); dg=")[0]; exec(src); one=np.ones(len(K)); dg=g.drop(columns='fruit').values; O=[]
J=lambda idx,bb=b,ex=None:(lambda k:gls(np.c_[one[idx],z(bb[idx]),dg[idx][:,dg[idx].any(0)],*( [ex[idx]] if ex is not None else [])],idx))(0)
def co(r): B,V,df=r[3],r[4],r[5]; return B[1],2*Tt.sf(abs(B[1]/np.sqrt(V[1,1])),df)
al=np.ones(len(K),bool); base=co(J(al)); print('joint bone',np.round(base,3))
dr=[]
for i in range(len(K)): k=al.copy(); k[i]=False; dr.append((K[i],*co(J(k))))
dr=pd.DataFrame(dr,columns=['dropped','b','p']).sort_values('p'); print('drop one species: b',dr.b.min().round(3),'to',dr.b.max().round(3),' P max',dr.p.max().round(3)); print(dr.tail(4).round(3).to_string())
gen=np.array([k.split('_')[0] for k in K]); dg_=[]
for q in np.unique(gen): k=gen!=q; dg_.append((q,(~k).sum(),*co(J(k))))
dq=pd.DataFrame(dg_,columns=['genus','n','b','p']).sort_values('p'); print('drop one genus: P max'); print(dq.tail(4).round(3).to_string())
ms=s.mass.values.copy(); ms[[k in('dermanura_anderseni','vampyriscus_brocki') for k in K]]=np.nan; k=np.isfinite(ms); print('with body mass',k.sum(),np.round(co(J(k,ex=np.where(k,ms,0)-np.nanmean(ms))),3))
k=m>=2; print('species in 2+ forests',k.sum(),np.round(co(J(k)),3)); k=m>=3; print('species in 3+ forests',k.sum(),np.round(co(J(k)),3))
fr=(s.guild=='fruit').values.astype(float); X2=np.c_[one,b,fr,b*fr]; r=gls(X2); print('slope: others',round(r[3][1],3),'difference for fruit-eaters',round(r[3][3],3),'P',round(2*Tt.sf(abs(r[3][3]/np.sqrt(r[4][3,3])),r[5]),3))
ps=[]
for i in range(len(K)):
    if not fr[i]: k=(fr==0)&(np.arange(len(K))!=i); q=gls(np.c_[one[k],z(b[k])],k); ps.append((K[i],q[3][1],2*Tt.sf(abs(q[3][1]/np.sqrt(q[4][1,1])),q[5])))
q=pd.DataFrame(ps,columns=['dropped','b','p']).sort_values('p'); print('other diets, drop one: P max',q.p.max().round(3),q.dropped.iloc[-1]); nf=fr==0
for gname in('animal_glean',): k=(s.guild==gname).values; q=gls(np.c_[one[k],z(b[k])],k); print(gname,k.sum(),'b',round(q[3][1],3),'P',round(2*Tt.sf(abs(q[3][1]/np.sqrt(q[4][1,1])),q[5]),3))
print(pd.DataFrame(dict(species=K,group=s.guild.values,ratio=np.exp(s.bone.values),position=y,forests=m))[nf].sort_values('ratio').round(2).to_string())
