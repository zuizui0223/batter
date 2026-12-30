"""python3 run.py : see PLAN.md"""
import os,io,contextlib; HERE9=os.path.dirname(os.path.abspath(__file__)); H4=os.path.join(HERE9,'../two_highs_v1'); buf=io.StringIO()
with contextlib.redirect_stdout(buf):
    src=open(os.path.join(H4,'run.py')).read().split("pd.set_option('display.width',250); print({p:")[0].replace('os.path.dirname(os.path.abspath(__file__))','H4',1); exec(src)
    PLX={k:v.copy() for k,v in PL.items()}
    HM=os.path.join(HERE9,'../macro_vertical_food_v1'); HH=os.path.join(HERE9,'../trait_three_niches_v1'); os.chdir(HH); exec(open('data.py').read().replace('os.path.dirname(os.path.abspath(__file__))','HH'))
os.chdir(HERE9); pd.set_option('display.width',260); from scipy.stats import rankdata
print({k:(v.region.nunique(),v.key.nunique()) for k,v in PLX.items()}); print('columns',list(PLX['A'].columns))
t.loc['lampronycteris_brachyotis','call_duration_ms']=np.nan  # 0.11 ms in the database, about a tenth of its family: treated as an error (2026-12-30)
U=pd.DataFrame(index=t.index); U['family']=fam.reindex(U.index); cf=U.family.isin(HD)|U.index.isin(HDS); lg=lambda c_:np.log(t[c_].where(t[c_]>0))
U['voice_low']=-lg('peak_frequency_khz').where(~cf); U['voice_long']=lg('call_duration_ms').where(~cf); U['finger']=lg('digit3_over_digit5'); U['aspect']=lg('aspect_ratio'); U['loading']=lg('wing_loading_N_m2'); U['mass']=lg('mass_g'); TRN=['voice_low','voice_long','finger','aspect','loading','mass']
br_=lambda f:pd.Series({k:f(c.loc[v]) for k,v in R.items() if len(v)>=5}); cells=br_(len)
N_=pd.DataFrame(index=U.index); N_['cold_winter']=-br_(lambda q:q.cold.mean()); N_['rain']=br_(lambda q:q.rain.mean()); N_['season']=br_(lambda q:q.season.mean()); sdT,sdR=br_(lambda q:q.cold.std()),br_(lambda q:q.rain.std()); b_=pd.concat([sdT,sdR,np.log(cells)],axis=1).dropna(); rr=b_.rank(); z_=lambda x:(x-x.mean())/x.std(); w_=(z_(rr[0])+z_(rr[1])).values; X_=np.c_[np.ones(len(rr)),rr[2]]; N_['climate_breadth']=pd.Series(w_-X_@np.linalg.lstsq(X_,w_,rcond=None)[0],index=b_.index)
N_['plant_share']=t.diet_plant_pct if 'diet_plant_pct' in t else np.nan; pr=pd.read_csv('../tools_two_niches_v1/results/species.csv').rename(columns={'Unnamed: 0':'k'}); pr=pr.set_index(pr.columns[0]); N_['beetles']=pr.beetle; N_['flies']=pr.fly; N_['moths']=pr.moth
fh=pd.read_csv('../macro_vertical_food_v1/results/bats_only_species_added.csv',index_col=0); N_['food_height']=fh.value; U['finger']=U.finger.where(~U.index.isin(fh.index),fh.finger.reindex(U.index)).fillna(U.finger)
DOM={'climate':['cold_winter','rain','season','climate_breadth'],'food type':['plant_share','beetles','flies','moths'],'food height':['food_height'],'height used':['in_forest','above_canopy']}
IN=pd.concat([PLX[k].assign(region=k+' '+PLX[k].region.astype(str)) for k in('A','B','D') if k in PLX],ignore_index=True); IN=IN.drop_duplicates(['region','key']); ycol='y' if 'y' in IN else [c_ for c_ in IN.columns if c_ not in('region','key')][0]
def strata(ax):
    if ax in('in_forest','above_canopy'):
        d=IN if ax=='in_forest' else PLX['C']; return [(q.key.values,q[ycol].values.astype(float)) for _,q in d.groupby('region')],4
    y=N_[ax].dropna(); f=U.family.reindex(y.index); return [(q.index.values,q.values.astype(float)) for _,q in y.groupby(f)],8
def rkz(a): r=rankdata(a,axis=-1); r=r-r.mean(-1,keepdims=True); s=np.sqrt((r**2).sum(-1,keepdims=True)); return r/np.where(s>0,s,1)
def matrix(U,NB=4999,seed=1,ctrl=None):
    rows,dm=[],[]
    for tr in TRN:
        v=U[tr].dropna(); ix=pd.Index(v.index); g=np.random.default_rng(seed); n=len(ix); base=v.values
        Sh=np.array([base[g.permutation(n)] for _ in range(NB)]); K_=cm.cov_of(np.array([back.get(k,k) for k in ix],dtype=object)); Bm=g.standard_normal((NB,n))@np.linalg.cholesky(K_+1e-6*np.eye(n)).T; Z={}
        for ax in [a for q in DOM.values() for a in q]:
            st,mn=strata(ax); num=[0,0,0]; W=0; m=0; sp=set(); sg=0
            for ks,y in st:
                j=ix.get_indexer(ks); ok=(j>=0)&np.isfinite(y); j,yy=j[ok],y[ok]
                if len(j)<mn or len(set(yy))<3 or len(set(base[j]))<3: continue
                ry=rkz(yy); w=max(len(j)-3,1); 
                for a,M_ in enumerate((base[None,:],Sh,Bm)): num[a]=num[a]+w*np.arctanh(np.clip(rkz(M_[:,j])@ry,-.999,.999))
                W+=w; m+=1; sp|=set(ks[ok]); sg+=np.sign(rkz(base[None,j])@ry)[0]>0
            if not W: continue
            z0,zs,zb=[q/W for q in num]; ps=(1+(np.abs(zs)>=abs(z0[0])-1e-12).sum())/(NB+1); pb=(1+(np.abs(zb)>=abs(z0[0])-1e-12).sum())/(NB+1); Z[ax]=(z0[0],zs,zb); rows.append(dict(trait=tr,axis=ax,rho=np.tanh(z0[0]),species=len(sp),strata=m,positive=int(sg),P_shuffle=ps,P_tree=pb,P=max(ps,pb)))
        for q,axs in DOM.items():
            axs=[a for a in axs if a in Z]
            if not axs: continue
            p=[]
            for k in(1,2): s=np.array([Z[a][k].std() for a in axs]); o=max(abs(Z[a][0])/s[i] for i,a in enumerate(axs)); nl=np.max([np.abs(Z[a][k])/s[i] for i,a in enumerate(axs)],axis=0); p.append((1+(nl>=o-1e-12).sum())/(NB+1))
            dm.append(dict(trait=tr,domain=q,P=max(p)))
    A,B=pd.DataFrame(rows),pd.DataFrame(dm); p=B.P.values; i=p.argsort(); h=np.zeros(len(p)); k=0
    for x,y in enumerate(i): k=max(k,min(1,p[y]*(len(p)-x))); h[y]=k
    B['Holm']=h; return A,B
def show(A,B): 
    o=[a for q in DOM.values() for a in q]; print(A.pivot(index='trait',columns='axis',values='rho').reindex(TRN)[[a for a in o if a in set(A.axis)]].round(2).to_string()); print(A.pivot(index='trait',columns='axis',values='P').reindex(TRN)[[a for a in o if a in set(A.axis)]].round(4).to_string()); print(A.pivot(index='trait',columns='axis',values='species').reindex(TRN)[[a for a in o if a in set(A.axis)]].to_string()); print(B.pivot(index='trait',columns='domain',values='Holm').reindex(TRN)[[d for d in DOM if d in set(B.domain)]].round(3).to_string())
if __name__=='__main__':
    print('\n## MAIN'); A,B=matrix(U); show(A,B); A.to_csv('results/matrix.csv',index=False); B.to_csv('results/domains.csv',index=False)
    print('\n## size held equal (rank residual on mass within family)'); V=U.copy()
    for tr in TRN[:-1]:
        q=U[[tr,'mass','family']].dropna(); a,b=q[tr].rank(),q.mass.rank(); a=a-a.groupby(q.family).transform('mean'); b=b-b.groupby(q.family).transform('mean'); f_=q[tr].rank().groupby(q.family).transform('mean'); V[tr]=a-b*(a*b).sum()/(b*b).sum()+f_
    TRN=TRN[:-1]; A2,B2=matrix(V,1999); show(A2,B2); A2.to_csv('results/matrix_size.csv',index=False)
