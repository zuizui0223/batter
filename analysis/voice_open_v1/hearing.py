"""python3 hearing.py : could hearing range alone make the 104 m result? One common height distribution for every species, detection radius from frequency (air absorption ISO 9613-1, spherical spreading), fitted by maximum likelihood; then does the voice still explain what is left?"""
from lib import *; from scipy.optimize import minimize
def alpha(f,T=15,RH=75,p=101.325):
    f=np.asarray(f,float)*1000; tr=(T+273.15)/293.15; pr=p/101.325; h=RH*10**(-6.8346*(273.16/(T+273.15))**1.261+4.6151)/pr; fo=pr*(24+4.04e4*h*(.02+h)/(.391+h)); fn=pr*tr**(-.5)*(9+280*h*np.exp(-4.17*(tr**(-1/3)-1)))
    return 8.686*f*f*(1.84e-11/pr*np.sqrt(tr)+tr**(-2.5)*(.01275*np.exp(-2239.1/(T+273.15))/(fo+f*f/fo)+.1068*np.exp(-3352/(T+273.15))/(fn+f*f/fn)))
def radius(f,m):
    a=alpha(f); lo,hi=.1,2000.
    for _ in range(60):
        x=(lo+hi)/2; lo,hi=(x,hi) if 20*np.log10(x/.1)+a*(x-.1)<m else (lo,x)
    return lo
g=pd.read_csv('../new_sources_v1/inputs/drone.csv').dropna(subset=['accepted_key']).groupby(['accepted_key','layer_rank'])['count'].sum().unstack(fill_value=0); g.columns=['ground','high']; g['kHz']=[np.exp(-L.peak[k]) for k in g.index]; V=add_traits(pd.DataFrame(dict(key=g.index,region='x',y=0))).set_index('key').V; g['V']=V
edges=np.arange(0,205,5.); mid=(edges[:-1]+edges[1:])/2
def cap(z0,r): return np.clip(r*r-(mid-z0)**2,0,None)   # area of the listening sphere at each height
for m in(70,80,90,100):
    r=np.array([radius(f,m) for f in g.kHz]); A=np.array([cap(1.5,x) for x in r]); B=np.array([cap(104,x) for x in r])
    def share(t): w=np.exp(t-t.max()); a,b=A@w,B@w; return np.clip(b/(a+b+1e-12),1e-6,1-1e-6)
    def nll(t): s=share(t); return -(g.high*np.log(s)+g.ground*np.log(1-s)).sum()/g[['ground','high']].values.sum()+1e-5*(np.diff(t)**2).sum()
    best=min((minimize(nll,x0,method='L-BFGS-B',options=dict(maxiter=3000)) for x0 in(np.zeros(len(mid)),-mid/20,-mid/50)),key=lambda o:o.fun); s=share(best.x); ob=g.high/(g.high+g.ground); res=np.log((g.high+.5)/(g.ground+.5))-np.log(s/(1-s)); k=(g.high+g.ground)>=10; c=np.corrcoef(rankdata(V[g.index][k]),rankdata(res[k]))[0,1]
    print(f'margin {m} dB: radius {r.min():.0f}-{r.max():.0f} m; explained share by common height only vs seen:',{a.split("_")[0][:3]+'_'+a.split("_")[1][:3]:(round(float(x),2),round(float(y),2)) for a,x,y in zip(g.index,s,ob)},'| left over against voice',round(c,2))
