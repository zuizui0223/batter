"""python3 rest.py : planned items 4 and 6, and intervals"""
from lib import *; exec(open('hearing.py').read().split("g=pd.read_csv")[0].split("from scipy.optimize import minimize")[1])
c=pd.read_csv('inputs/eurobats_areas.csv').set_index('accepted_key').eq('Y'); land=[x for x in c.columns if x not in('WaterBodies','Wetland')]; op=['OpenHabitat','Grassland']; y=c[op].sum(axis=1)/c[land].sum(axis=1).replace(0,np.nan); d=add_traits(pd.DataFrame(dict(region='EUROBATS',key=y.index,y=y.values)).dropna()); r=pool(d,'V'); print('expert feeding areas: open share',{k:(round(float(v),3) if not isinstance(v,(dict,int)) else v) for k,v in r.items()})
M=pd.read_csv('results/main_rows.csv'); A=pd.read_csv('results/all_rows.csv'); G=A[A.region.isin(['Cansiglio','Aargau','Belarus'])].copy(); G['kHz']=[np.exp(-p) for p in G.peak]; q=G.y.clip(.02,.98); G['ly']=np.where(G.region=='Cansiglio',G.y,np.log(q/(1-q))); out=[]
r25=radius(25,80); a25=alpha(25)
for ratio in(1,1.12,1.5,2,3,5):
    for e in(1,2,3):
        cl=r25/ratio; extra=(80-20*np.log10(cl/.1))/(cl-.1)-a25
        def rad(f,x):
            lo,hi=.1,2000.
            for _ in range(60): m=(lo+hi)/2; lo,hi=(m,hi) if 20*np.log10(m/.1)+(alpha(f)+x)*(m-.1)<80 else (lo,m)
            return lo
        corr=np.array([e*np.log(rad(f,0)/rad(f,extra*(f/25))) for f in G.kHz]); h=G.assign(y=G.ly-corr); p=pool(h,'V',n=1999); out.append((ratio,e,round(float(p['rho']),2),round(p['p_shuffle'],3),round(p['p_tree'],3)))
print('three gap regions, corrected for shorter hearing range in closed forest (radius ratio at 25 kHz, power, rho, P):'); [print('  ',x) for x in out if x[1] in(1,3)]
def ci(d,minn=4):
    p=pool(d,'V',n=99,minn=minn); z=np.arctanh([x[0] for x in p['regions'].values()]); w0=np.array([max(x[1]-3,1) for x in p['regions'].values()],float); v=1.06/w0; w=1/v; k=len(z); m=(w*z).sum()/w.sum(); Q=(w*(z-m)**2).sum(); t2=max(0,(Q-(k-1))/(w.sum()-(w**2).sum()/w.sum())); W=1/(v+t2); m=(W*z).sum()/W.sum(); se=max(np.sqrt((W*(z-m)**2).sum()/(k-1)/W.sum()),np.sqrt(1/W.sum())); c_=TD.ppf(.975,k-1); return [round(float(np.tanh(x)),2) for x in(m,m-c_*se,m+c_*se)]
X=pd.read_csv('results/no_recorder_rows.csv'); print('random-effects value and 95% interval: no recorder',ci(X),'| planned',ci(M),'| gaps + above',ci(A[A.kind!='open land']),'| gaps',ci(A[A.kind=='gap']),'| above',ci(A[A.kind=='above canopy']),'| open land',ci(A[A.kind=='open land']))
