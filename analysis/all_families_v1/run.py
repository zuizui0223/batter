"""python3 run.py : see PLAN.md"""
import os; H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H+'/../meta_v1'); exec(open('analyse.py').read().split("B=synth(PH,'bone')")[0]); os.chdir(H); rng=np.random.default_rng(1910); from itertools import combinations
base=D.dropna(subset=['bone']).drop_duplicates('taxon_key').set_index('taxon_key').bone; T_=[(k,v,1,'measured mean in database') for k,v in base.items()]
al={'eptesicus_nilssonii':['eptesicus_nilssonii','cnephaeus_nilssonii']}
for l in open('inputs/ranges.txt').read().split('\n')[1:]:
    w=l.split()
    if len(w)==6: a=(float(w[4])+float(w[5]))/(float(w[2])+float(w[3])); T_.append((w[1],np.log(a),4 if w[0].startswith('A') else 2,'Andersen 1912 range' if w[0].startswith('A') else 'Dietz & von Helversen 2004 range'))
o=pd.read_csv('inputs/orkney.csv'); o['k']=o.voucher_binomial.fillna(o.specimen_taxon).str.lower().str.replace(' ','_').replace({'ptenochirus_jagori':'ptenochirus_jagorii','pipistrellus_subflavus':'perimyotis_subflavus'})
for r in o.itertuples():
    if np.isfinite(r.digit3_over_digit5): T_.append((r.k,np.log(r.digit3_over_digit5),3 if r.life_stage=='adult' else 4,'CT specimen '+r.life_stage))
T_+=[('epomops_buettikoferi',np.log(188/143),3,'Jentink 1888'),('micropteropus_pusillus',np.log(870.1/654.7),3,'Kikwit series'),('ptenochirus_jagorii',np.log(1.338631),4,'CT subadult'),('lissonycteris_angolensis',np.log(1.358618),4,'CT subadult, as myonycteris'),('myonycteris_torquata',np.log(107/80),4,'Andersen, related form')]
for r in pd.read_csv('inputs/start.csv').itertuples(): f3=r.tip*r.forearm; T_.append((r.key,np.log(f3/((r.forearm+f3)/r.aspect)),4,'Start 1974 index'))
F=pd.DataFrame(T_,columns=['taxon_key','log_ratio','level','source']).sort_values(['taxon_key','level']); F=F.drop_duplicates('taxon_key'); F=F[F.taxon_key.isin(D.taxon_key)]; F.to_csv('results/finger_values.csv',index=False); print(F.level.value_counts().sort_index().to_dict()); fam=D.drop_duplicates('taxon_key').set_index('taxon_key').family
print(F.assign(fam=F.taxon_key.map(fam)).pivot_table(index='fam',columns='level',values='log_ratio',aggfunc='size',fill_value=0).assign(species=fam.value_counts()).to_string())
def withb(d,L): m=F[F.level<=L].set_index('taxon_key').log_ratio; return d.assign(bone=d.taxon_key.map(m))
CAP=D[D.method=='capture']; REC=D[(D.method=='acoustic')&(D.invertebrate_diet.fillna(100)>=90)&(D.landscape_id!='Greensboro')]; OW=['Tai','Afi_CrossRiver','Mulanje','Makiling','Palanan','Polillo_Sibulan','Duco_Luzon_Mindanao','Kuala_Lompat','Sepilok']
ALL=D[D.landscape_id!='Greensboro'].copy(); ALL['landscape_id']=ALL.landscape_id+' '+ALL.method; ALL['panel_id']=ALL.panel_id.astype(str)+' '+ALL.method; O=[]
def add(nm,d,L):
    r=synth(withb(d,L),'bone',n=4999); f=r['F']; O.append(dict(test=nm,levels=f'1-{L}',forests=r['k'],species=r['species'],families=d[d.taxon_key.isin(F[F.level<=L].taxon_key)].family.nunique(),positive=r['positive'],rho=r['rho'],lo=r['lo'],hi=r['hi'],p_shuffle=r['p_shuffle'],p_tree=r['p_tree'])); return f
f1=add('F1 insect-eaters, recordings (as in meta_v1)',REC,1); f2=add('F1 insect-eaters, recordings',REC,2); f3=add('F1 insect-eaters, recordings',REC,3); print(f3.round(2).to_string())
for L in(3,4):
    try: g=add('F2 Old World captures',CAP[CAP.landscape_id.isin(OW)],L); print(g.round(2).to_string())
    except Exception as e: print('F2',L,repr(e)[:80])
NP=ALL[ALL.family!='Phyllostomidae']
for L in(1,2,3,4): g=add('F3 all families but Phyllostomidae',NP,L)
print(g.round(2).to_string()); add('F3 without recordings',NP[NP.method=='capture'],4) if True else None
for L in(1,3): add('F4 all families',ALL,L)
O=pd.DataFrame(O); O.to_csv('results/tests.csv',index=False); print(O.round(3).to_string())
# F5 pairs inside a family
def pairs(d,L):
    x=withb(d,L).dropna(subset=['bone']); R=[]
    for (l,p),h in x.groupby(['landscape_id','panel_id']):
        for q,hh in h.groupby('family'):
            for a,b in combinations(hh.itertuples(),2):
                if a.bone!=b.bone and a.q!=b.q: R.append((l,q,a.taxon_key,b.taxon_key,float((a.bone>b.bone)==(a.q>b.q))))
    return pd.DataFrame(R,columns=['f','family','a','b','ok'])
Pp=pairs(ALL,3); G=[]
for q,h in Pp.groupby('family'):
    sp=sorted(set(h.a)|set(h.b)); v=F.set_index('taxon_key').log_ratio[sp]; ob=h.groupby('f').ok.mean().mean(); y=h.ok.values; s=np.array([np.sign(v[a]-v[b]) for a,b in zip(h.a,h.b)]); up=np.where(y==1,s,-s); ia=[sp.index(a) for a in h.a]; ib=[sp.index(b) for b in h.b]; w=(1/h.groupby('f').ok.transform('size')/h.f.nunique()).values; nu=[]
    for _ in range(4999): z=rng.permutation(v.values); nu.append(((np.sign(z[ia]-z[ib])==up)*w).sum())
    G.append(dict(family=q,species=len(sp),forests=h.f.nunique(),pairs=len(h),bigger_ratio_higher=ob,p_two_sided=min(1,2*min((1+(np.array(nu)>=ob).sum())/5000,(1+(np.array(nu)<=ob).sum())/5000))))
G=pd.DataFrame(G); G.to_csv('results/within_family_bone.csv',index=False); print(G.round(3).to_string())
# order repeats inside families
R=[]
for meth,d in(('capture',CAP),('acoustic',D[(D.method=='acoustic')&(D.landscape_id!='Greensboro')])):
    t=d.groupby(['taxon_key','landscape_id']).q.mean().unstack()
    for q in fam.unique():
        sp=[k for k in t.index if fam[k]==q]; ag=[]
        for a,b in combinations(sp,2):
            z=np.sign((t.loc[a]-t.loc[b]).dropna().values); z=z[z!=0]
            if len(z)>=2: m=(z>0).sum(); k=len(z); ag.append(((m*(m-1)+(k-m)*(k-m-1))/(k*(k-1)),a,b))
        if len(ag)>=3:
            ob=np.mean([x[0] for x in ag]); nu=[]
            V=t.loc[sp].values
            for _ in range(999):
                U=V.copy()
                for j in range(U.shape[1]): i=np.where(np.isfinite(U[:,j]))[0]; U[i,j]=U[rng.permutation(i),j]
                g=[]
                for _,a,b in ag:
                    z=np.sign(U[sp.index(a)]-U[sp.index(b)]); z=z[np.isfinite(z)&(z!=0)]; k=len(z)
                    if k>=2: m=(z>0).sum(); g.append((m*(m-1)+(k-m)*(k-m-1))/(k*(k-1)))
                nu.append(np.mean(g))
            R.append(dict(method=meth,family=q,species=len({x for _,a,b in ag for x in(a,b)}),pairs=len(ag),same_order=ob,chance=np.mean(nu),p=(1+(np.array(nu)>=ob).sum())/1000))
R=pd.DataFrame(R); R.to_csv('results/within_family_order.csv',index=False); print(R.round(3).to_string())
