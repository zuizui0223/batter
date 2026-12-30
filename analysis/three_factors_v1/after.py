"""python3 after.py : see AMENDMENT.md"""
import os; HERE6=os.path.dirname(os.path.abspath(__file__)); src=open(os.path.join(HERE6,'run.py')).read().split("RF,RI=dict(resource=['stature'])")[0].replace('os.path.dirname(os.path.abspath(__file__))','HERE6',1); exec(src)
from scipy.stats import norm
print('\nspread of the raw height values by place'); print(INS.groupby('region').y.agg(['size','min','max','std']).round(2).to_string())
ns=lambda d:d.assign(y=d.groupby('region').y.transform(lambda x:norm.ppf((x.rank()-.5)/len(x)) if len(x)>1 else 0*x))
def joint(f,B=1999):
    g=np.random.default_rng(5); al=sum(f.ix.values(),[]); o=f.r2(f.Z,al); a=[];b=[]; C=np.corrcoef(f.Z.T); K=np.linalg.cholesky(C+1e-6*np.eye(len(C)))
    for _ in range(B): a.append(f.r2(f.Z[g.permutation(len(f.sk))],al)); b.append(f.r2((f.L@g.standard_normal(f.Z.shape))@K.T,al))
    a,b=np.array(a),np.array(b); return dict(full=o,mean_shuffle=a.mean(),mean_tree=b.mean(),null95=max(np.quantile(a,.95),np.quantile(b,.95)),P_shuffle=(1+(a>=o).sum())/(B+1),P_tree=(1+(b>=o).sum())/(B+1))
C_=dict(capture=BL['capture']); D_=dict(detect=BL['detect']); RF=dict(resource=['stature']); RI=dict(resource=['prey']); V1=dict(detect=['peak']); K1=dict(capture=['ratio']); O=[]; J=[]
def run_(nm,d,bl,B=1999): o=go(nm,d,bl,B); O.append(o); j=dict(sample=nm,**joint(Frame(d,bl))); J.append(j); print('   all together: '+', '.join(f'{k} {v:.3f}' for k,v in j.items() if k!='sample'),flush=True); return o
I2,B2,C2=ns(INS),ns(IB.assign(v=1.)),ns(IC.assign(v=1.)); m=run_('insect, rank scores',I2,{**D_,**C_},4999)
p1,p2=m[(m.block=='detect')&(m.after!='')].P.iloc[0],m[(m.block=='capture')&(m.after!='')].P.iloc[0]; pr=np.array([.4816,.5508,p1,p2]); i=pr.argsort(); hh=np.zeros(4); mm=0
for a_,b_ in enumerate(i): mm=max(mm,min(1,pr[b_]*(4-a_))); hh[b_]=mm
print('MAIN A again, Holm: fruit capture|resource, resource|capture, insect detect|capture, capture|detect',hh.round(3))
run_('insect inside, rank',B2,{**D_,**C_}); run_('insect above canopy, rank',C2,{**D_,**C_}); run_('insect, rank, one variable each',I2,{**V1,**K1}); run_('insect inside, one variable each',B2,{**V1,**K1}); run_('insect above, one variable each',C2,{**V1,**K1}); run_('insect + prey height, rank',I2,{**D_,**C_,**RI}); run_('fruit, rank',ns(FR),{**C_,**RF}); run_('fruit, one variable each',FR,{**K1,**RF}); run_('fruit',FR,{**C_,**RF})
pd.concat(O).to_csv(OUT_+'A_after.csv',index=False); pd.DataFrame(J).to_csv(OUT_+'A_joint.csv',index=False)
print('\nshare of the species variance (REML) removed, fruit-eaters'); f=Frame(FR,{**C_,**RF}); d=f.d; X0=np.ones((len(d),1)); a0=M.fit(d.y.values,d.v.values,f.fi,f.si)[0]; T_=[]
for nm,cs in(('capture',['capture']),('resource',['resource']),('both',['capture','resource'])):
    X=np.column_stack([X0,f.Z[f.si][:,sum([f.ix[c] for c in cs],[])]]); a1=M.fit(d.y.values,d.v.values,f.fi,f.si,X)[0]; T_.append((nm,a0[1],a1[1],1-a1[1]/a0[1],a0[2],a1[2])); print('  %s: species variance %.2f -> %.2f (removed %.2f); species x forest %.2f -> %.2f'%T_[-1])
print('correlation between species: ratio and stature',np.round(np.corrcoef(f.Z.T),2).tolist())
