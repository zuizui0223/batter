"""python3 hunters.py > results/hunters.txt : exploratory, after the main tests of PLAN2.md failed - is call length tied to height only in bats that hunt animals?"""
import os,io,contextlib; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); src=open('measured.py').read(); g=dict(__file__=os.path.join(HERE,'measured.py'))
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index("print('## MAIN")],g)
pool,E,c,a,t,np,pd,FAM,G=[g[k] for k in('pool','E','c','a','t','np','pd','FAM','G')]; rk=g['rankdata']; cm=g['cm']; back=g['back']
v_=t[['diet_fruit_pct','diet_nectar_pct']].sum(axis=1,min_count=1).fillna(t.diet_plant_pct); veg=lambda k:bool(t.foraging_group.get(k) in('fruit','nectar') or (not isinstance(t.foraging_group.get(k),str) and v_.get(k,0)>=50)) # corrected after newplaces.py: species with no reviewed group are sorted by diet
for d in(c,a): d['finger']=np.log(d.key.map(t.digit3_over_digit5)); d['plants']=d.key.map(veg)
both=pd.concat([c.assign(region='net '+c.region),a.assign(region='mic '+a.region)],ignore_index=True)
def line(l,d,x='dur',minn=5,**k):
    try: r=pool(E(d),x,minn=minn,**k); print('%-58s forests %2d species %3d rho %+.2f positive %2d/%-2d P shuffle %.4f tree %.4f'%(l,r['k'],r['species'],r['rho'],r['positive'],r['k'],r['p_shuffle'],r['p_tree'])); return r
    except Exception as e: print('%-58s not possible'%l)
H=lambda d:d[~d.plants]; P=lambda d:d[d.plants]
print('## call length'); r=line('hunters, nets',H(c)); print('   ',r['regions']); line('hunters, recordings',H(a)); line('hunters, nets + recordings',H(both)); line('hunters, both, body mass out',H(both),ctrl=['mass']); line('hunters, nets, body mass out',H(c),ctrl=['mass']); line('hunters, nets, 4+ species',H(c),minn=4); line('hunters, nets, 5+ captures',H(c[c.n>=5])); line('hunters, nets, 10+ captures, 4+ species',H(c[c.n>=10]),minn=4); line('hunters, both, 10+ records',H(both[both.n>=10]))
for f in('Phyllostomidae','Molossidae','Vespertilionidae','Emballonuridae'): line('hunters, both, without '+f,H(both[both.fam!=f]))
line('hunters, nets, leaf-nosed only, 4+',H(c[c.fam=='Phyllostomidae']),minn=4); line('plant eaters, nets',P(c))
print('\n## finger ratio'); line('hunters, nets',H(c),'finger'); line('plant eaters, nets',P(c),'finger'); line('hunters, recordings',H(a),'finger'); line('hunters, nets, finger with call length out',H(c),'finger',ctrl=['dur']); line('hunters, nets, call length with finger out',H(c),'dur',ctrl=['finger'])
# difference between hunters and plant eaters
def prepz(d):
    d=E(d).dropna(subset=['dur','y']); L=[h for _,h in d.groupby('region') if len(h)>=5 and h.dur.nunique()>1 and h.y.nunique()>1]; S=sorted({k for h in L for k in h.key}); ix=pd.Index(S); v=d.drop_duplicates('key').set_index('key').dur[S].values; w=np.array([len(h)-3 for h in L],float)
    def z(V):
        o=0
        for h,wi in zip(L,w): X=V[:,ix.get_indexer(h.key)]; X=rk(X,axis=1); X=X-X.mean(1,keepdims=True); y=rk(h.y.values); y=y-y.mean(); o=o+wi*np.arctanh(np.clip(X@y/np.sqrt((X**2).sum(1)*(y@y)),-.97,.97))
        return o/w.sum()
    K=cm.cov_of(np.array([back.get(k,k) for k in S])); return z,v,np.linalg.cholesky(K+1e-6*np.eye(len(S)))
rng=np.random.default_rng(3); n=9999; A,B=prepz(H(c)),prepz(P(c)); o=A[0](A[1][None])[0]-B[0](B[1][None])[0]; s=lambda q:q[0](q[1][np.array([rng.permutation(len(q[1])) for _ in range(n)])]); b=lambda q:q[0](rng.standard_normal((n,len(q[1])))@q[2].T); print('\nhunters minus plant eaters (Fisher z): %+.2f, P shuffle %.4f tree %.4f'%(o,*[(1+(np.abs(k(A)-k(B))>=abs(o)).sum())/(n+1) for k in(s,b)]))
print('\n## who reaches the lower floor: species with under a third in the upper layer'); 
for l,d in(('nets',c),('recordings',a)):
    S=d.groupby('key').agg(y=('y','mean'),fam=('fam','first'),dur=('dur','first'),hd=('hd','first'),plants=('plants','first')); S['kind']=np.where(S.fam=='Pteropodidae','no larynx sonar',np.where(S.hd,'long constant tone',np.where(S.dur.isna(),'not measured',np.where(np.exp(S.dur)<=5,'short','long')))); S['kind']+=np.where(S.plants&(S.kind=='short'),', plants',''); print(l,'; '.join('%s %d/%d'%(k,(h.y<1/3).sum(),len(h)) for k,h in S.groupby('kind'))); print('   long but low:',S[(S.kind=='long')&(S.y<1/3)].assign(ms=np.exp(S.dur)).round(2)[['fam','y','ms']].to_dict('index'))
print('\n## without calls under 0.5 ms (two species, likely errors in the source) ')
bad=lambda d:d[~(d.dur<np.log(.5))]; line('hunters, nets',H(bad(c))); line('hunters, recordings',H(bad(a))); line('hunters, nets + recordings',H(bad(both))); line('hunters, both, 10+ records',H(bad(both[both.n>=10])))
