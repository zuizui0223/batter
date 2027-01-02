"""python3 what_moves.py > results/what_moves.txt : when two species of one genus in one forest do part in height, what differs between them? (exploratory, after coliving.py)"""
import os,numpy as np,pandas as pd; os.chdir(os.path.dirname(os.path.abspath(__file__))); from scipy.stats import rankdata; T='../../database/tables/'; rng=np.random.default_rng(71); NB=9999; G=lambda k:k.split('_')[0]; t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); f=pd.read_csv('../ground_floor_v1/results/rows.csv'); f=f[f.fam.notna()]
def run(minn,drop=(),quiet=False):
    h=f[(f.n>=minn)&~f.key.map(G).isin(drop)]; R=[]
    for fo,q in h.groupby('forest'):
        k=q.key.values; u=q.up.values
        for i in range(len(k)):
            for j in range(len(k)):
                if i<j and G(k[i])==G(k[j]): R.append((fo,*sorted((k[i],k[j])),(u[j]-u[i])*(1 if k[i]<k[j] else -1)))
    P=pd.DataFrame(R,columns='forest a b d'.split()).groupby(['a','b']).agg(d=('d','mean'),forests=('forest','nunique')).reset_index(); P['g']=P.a.map(G); out=[]
    for c,n in(('digit3_over_digit5','finger ratio'),('mass_g','body mass'),('peak_frequency_khz','call pitch'),('aspect_ratio','wing aspect ratio'),('wing_loading_N_m2','wing loading')):
        x=np.log(t[c]); q=P.assign(x=P.b.map(x)-P.a.map(x)).dropna(subset=['x']); sp=sorted(set(q.a)|set(q.b)); ix={s:i for i,s in enumerate(sp)}; v=np.array([x[s] for s in sp]); ia=q.a.map(ix).values; ib=q.b.map(ix).values; g=np.array([G(s) for s in sp]); w=1/q.groupby('g').g.transform('size').values; w=w/w.sum(); d=q.d.values
        cs=lambda a,b,w:(w*a*b).sum()/np.sqrt((w*a*a).sum()*(w*b*b).sum()); rk=lambda a:np.sign(a)*rankdata(np.abs(a)); st=lambda v:(cs(v[ib]-v[ia],d,w),cs(rk(v[ib]-v[ia]),rk(d),np.ones(len(d))/len(d)),np.corrcoef(rankdata(np.abs(v[ib]-v[ia])),rankdata(np.abs(d)))[0,1]); o=st(v); gi=[np.where(g==s)[0] for s in set(g)]; Z=[]
        for _ in range(NB):
            z=v.copy()
            for q_ in gi: z[q_]=v[rng.permutation(q_)]
            Z.append(st(z))
        Z=np.array(Z); p=[(1+(np.abs(Z[:,i]-(0 if i<2 else Z[:,2].mean()))>=abs(o[i]-(0 if i<2 else Z[:,2].mean()))-1e-12).sum())/(NB+1) for i in range(3)]; sgn=np.sign(v[ib]-v[ia])*np.sign(d); out.append((n,len(q),q.g.nunique(),*o,*p,(sgn>0).sum(),(sgn!=0).sum()))
    r=pd.DataFrame(out,columns='trait pairs genera signed signed_rank size_rank P_signed P_signed_rank P_size same_side of'.split()); print('\n## %d+ captures%s'%(minn,' without '+','.join(drop) if drop else '')); print(r.round(3).to_string(index=False)); return P
P=run(5); run(3); run(10); run(5,('phyllostomus',)); run(5,('artibeus',))
x=np.log(t.digit3_over_digit5); q=P.assign(finger=(P.b.map(x)-P.a.map(x))).dropna(); q=q.assign(up=np.where(q.finger>0,q.b,q.a),low=np.where(q.finger>0,q.a,q.b),floor=np.where(q.finger>0,q.d,-q.d)*100,finger=q.finger.abs()*100).sort_values('finger',ascending=False); print('\n'+q[['up','low','forests','finger','floor']].round(1).to_string(index=False)); q.to_csv('results/finger_pairs.csv',index=False)
