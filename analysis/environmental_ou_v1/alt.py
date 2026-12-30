from model import *
import model
if sys.argv[1]=='instant':
 model.design=lambda C,HX,g,a: HX[0]@HX[1]
 jobs=[(k,'BM') for k in ['capture','fruit','sound','sound_core','sound_measured']]
else:jobs=[('sound','tips'),('sound','OU7')]
out=[]
for k,sc in jobs:
 print(k,sc,flush=True)
 b,_=fit(k,sc);out.append(b[b.model=='OU'])
 pd.concat(out).to_csv(sys.argv[1]+'.csv',index=False)
