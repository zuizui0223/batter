"""python3 consistency.py : in how many places does each trait point the same way (A nets, B recordings inside, C above canopy); added after the result"""
import os; HERE4=os.path.dirname(os.path.abspath(__file__)); src=open(os.path.join(HERE4,'run.py')).read().split("pd.set_option('display.width',250); print({p:")[0].replace('os.path.dirname(os.path.abspath(__file__))','HERE4',1); exec(src)
PL['ALL']=pd.concat([A.assign(region='A '+A.region),B.assign(region='B '+B.region),C.assign(region='C '+C.region)],ignore_index=True); O=[]
for tr in TN:
    r,info=test(['ALL'],tr); z,w,reg=info[0]; q=[(a,float(np.tanh(x)),n) for (a,n),x in zip(reg,z)]; m=(w*z).sum()/w.sum(); Q=(w*(z-m)**2).sum()/1.06; k=len(z); O.append(dict(trait=tr,rho=r['ALL'],P=r['ALL_P'],places=k,positive=sum(x[1]>0 for x in q),species=r['ALL_species'],I2=max(0,1-(k-1)/Q),A=f"{sum(x[1]>0 for x in q if x[0][0]=='A')}/{sum(x[0][0]=='A' for x in q)}",B=f"{sum(x[1]>0 for x in q if x[0][0]=='B')}/{sum(x[0][0]=='B' for x in q)}",C=f"{sum(x[1]>0 for x in q if x[0][0]=='C')}/{sum(x[0][0]=='C' for x in q)}"))
O=pd.DataFrame(O); print(O.round(4).to_string()); O.to_csv(RES+'/consistency.csv',index=False)
R_=[]
for tr in TN:
    _,info=test(['ALL'],tr,n=9); z,w,reg=info[0]; R_+=[dict(trait=tr,place=a[0],region=a[2:],rho=float(np.tanh(x)),n=n) for (a,n),x in zip(reg,z)]
pd.DataFrame(R_).to_csv(RES+'/by_region.csv',index=False)
