"""python3 check_bone.py : is the plan's shuffle test for slope 1 fair when cool forests are all small? Then the bone and voice results inside warm and cool forests."""
import os; H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H+'/../meta_v1')
exec(open('analyse.py').read().split("B=synth(PH,'bone')")[0]); rng=np.random.default_rng(99)
G=pd.read_csv(H+'/inputs/site_temperature.csv').set_index('landscape_id')
def parts(z,x,w):
    xc=x-(w*x).sum(-1,keepdims=True)/w.sum(-1,keepdims=True); s=(w*xc*xc).sum(-1); return (w*xc*z).sum(-1)/s,np.sqrt(1.06/s)
out=[]
for nm,f in(('bone',pd.read_csv(H+'/results/forest_bone.csv')),('voice',pd.read_csv(H+'/results/forest_voice.csv'))):
    f['T']=f.forest.map(G['T']); f=f.dropna(subset=['T']); z,x,w=f.z.values,f['T'].values,f.w.values; k=len(z)
    def ps(z,n=1999):
        X=x[np.argsort(rng.random((n,k)),axis=1)]; W=np.broadcast_to(w,X.shape); b,se=parts(z,X,W); b0,s0=parts(z,x,w); return b0,s0,(1+(abs(b)>=abs(b0)-1e-12).sum())/(n+1),(1+(abs(b/se)>=abs(b0/s0)-1e-12).sum())/(n+1)
    b,s,p1,p2=ps(z,19999); sim=np.array([ps((w*z).sum()/w.sum()+rng.standard_normal(k)*np.sqrt(1.06/w),499)[2:] for _ in range(2000)])
    out.append(dict(set=nm,k=k,slope=b,se=s,p_normal=2*norm.sf(abs(b/s)),p_plan=p1,p_studentized=p2,false_positive_plan=(sim[:,0]<=.05).mean(),false_positive_studentized=(sim[:,1]<=.05).mean(),corr_T_weight=np.corrcoef(x,w)[0,1]))
o=pd.DataFrame(out); o.to_csv(H+'/results/slope_test_check.csv',index=False); print(o.round(4).to_string())
R=[]
for nm,d,x,cuts in(('bone',PH,'bone',[('T 24 or more',24,99),('T below 24',0,24),('T 26 or more',26,99),('T 24 to 26',24,26)]),('voice',REC,'voice',[('T below 12',0,12),('T 24 or more',24,99)])):
    for l,a,b in cuts:
        t=d.landscape_id.map(G['T']); r=synth(d[(t>=a)&(t<b)],x,n=9999); R.append(dict(set=nm,forests=l,**{q:r.get(q) for q in('k','species','positive','rho','lo','hi','p_shuffle','p_tree')},names=' '.join(r['F'].forest)))
R=pd.DataFrame(R); R.to_csv(H+'/results/by_temperature.csv',index=False); print(R.round(4).to_string())
