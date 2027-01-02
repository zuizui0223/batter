exec(open('interaction.py').read().split('R=[];L=[]')[0])
R=[]
for name,h in [('capture',D[D.method=='capture']),('anchors',D[D.n>=4]),('nonfruit',D[~D.fruit]),('both',D[(D.method=='capture')&(D.n>=4)])]:
 h=h[h.same]
 v=collapse(h);h=h[h.pair.isin(v.index)]
 fs=sorted(set(h.f)|set(h.u));sp=sorted(set(v.a)|set(v.b))
 b=estimate(v,0)
 F=pd.DataFrame([estimate(collapse(h[(h.f!=k)&(h.u!=k)]),0) for k in fs],index=fs)
 S=pd.DataFrame([estimate(v[(v.a!=k)&(v.b!=k)],0) for k in sp],index=sp)
 for k,val in b.items():
  ci=F[k].std(ddof=0,skipna=False)*np.sqrt(len(fs)-1)*t.ppf(.975,len(fs)-1)
  R.append([name,k,len(fs),len(sp),len(v),val,val-ci,val+ci,S[k].min(),S[k].max()])
o=pd.DataFrame(R,columns='model term groups species pairs beta lo hi smin smax'.split())
o.to_csv('robust.csv',index=False)
print(o[o.term.isin(['distance_dsound','site_dsound','raw_dsound','split_dlow','split_dlong'])].round(3))
