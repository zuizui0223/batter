"""Within-region signed gap changes with two community axes. Descriptive slopes only."""
from thermal import *
def partial(e,scheme,scope,alt,pcs):
 r=blocks(e,scheme)
 a=L[L.f1.isin(e.index)&L.f2.isin(e.index)].copy()
 a['region']=a.f1.map(r)
 a=a[a.region==a.f2.map(r)]
 if scope!='all':a=a[a.stable]
 if scope=='min3':a=a[a.groupby('held').sa.transform('size')>=3]
 if scope=='other':a=a[(a.sa!='artibeus_lituratus')|(a.sb!='carollia_perspicillata')]
 X=e[['temperature','season','npp','tree']+alt].copy()
 # PCA on binary membership, no abundance or stratum counts.
 b=comm.loc[e.index];b=b-b.mean()
 u,s,v=np.linalg.svd(b.values,full_matrices=False)
 for j in range(pcs):X['pc'+str(j)]=u[:,j]*s[j]
 w=weight(a)**.5
 x=(X.loc[a.f2].values-X.loc[a.f1].values)*w[:,None]
 y=a.delta.values*100*w
 t=x[:,0];controls=x[:,1:]
 residual=t-controls@np.linalg.lstsq(controls,t,rcond=None)[0]
 slope=(residual@y)/(residual@t)
 return [a.region.nunique(),a.held.nunique(),len(a),np.linalg.matrix_rank(x),slope,1-residual@residual/(t@t),np.sqrt(residual@residual)]
rows=[]
for sc in schemes:
 for alt in [['elevation'],['grid_alt'],['elevation','grid_alt']]:
  for pcs in [0,1,2,3]:
   for mask in ['stable','all','min3','other']:
    for f in (['none']+list(E.index) if sc=='main' and pcs==2 and mask=='stable' else ['none']):
     rows.append([sc,'+'.join(alt),pcs,mask,f,*partial(E.drop(index=f,errors='ignore'),sc,mask,alt,pcs)])
o=pd.DataFrame(rows,columns='scheme altitude axes scope omitted blocks edges rows rank slope R2_T rms_T'.split())
o.to_csv('thermal_partial.csv',index=False)
print(o.query("scheme=='main' and scope=='stable' and omitted=='none'").round(3).to_string(index=False))
print(o.query("scheme=='main' and scope=='stable' and altitude=='elevation' and axes==2")[['omitted','slope']].round(2))

