"""Post hoc diagnostic: can wing direction flag when history transfers?"""
import numpy as np
import pandas as pd
from records import OUT,KEY,save


def regression(v,group,controls):
    w=v.w.to_numpy()
    g=v.margin.to_numpy()/100
    d=np.abs(v.W.to_numpy())/10
    Z=np.ones((len(v),1))
    if controls:
        Z=np.column_stack([Z,g,g*g,g**3])
    if controls>=2:
        Z=np.column_stack([Z,d,d*d,d**3,np.log(v.n_donors),
                           pd.get_dummies(v.target,dtype=float).to_numpy()])
    A=np.sqrt(w)[:,None]*np.column_stack([Z,v.aligned])
    b=np.sqrt(w)*v.score_history
    coeff=np.linalg.lstsq(A,b,rcond=None)[0]
    assert np.linalg.matrix_rank(A)>np.linalg.matrix_rank(A[:,:-1])
    return dict(subset=group,controls=controls,rows=len(v),pairs=v.groupby(KEY).ngroups,
                forests=v.target.nunique(),aligned_minus_opposed=coeff[-1])


def compare(v,name):
    a=v[v.aligned]
    b=v[~v.aligned]
    def score(x):
        return np.average(x.score_history,weights=x.w) if len(x) else np.nan
    return dict(group=name,rows=len(v),same_rows=len(a),opposed_rows=len(b),
                same=score(a),opposed=score(b),difference=score(a)-score(b))


def priority(v,fraction):
    # Compare confidence rankings on the same fraction of test rows in each forest.
    # Partially include any ties at the boundary. Never change the history direction.
    def high(score):
        m=len(v)*fraction
        n=score.rank(method="min",ascending=False)-1
        mass=np.clip((m-n)/(score.rank(method="max",ascending=False)-n),0,1)
        assert abs(mass.sum()-m)<1e-8
        return (mass@v.score_history)/m
    simple=high(v.margin)
    hist=high(np.sign(v.X)*(v.history_p-.5))
    joint=high(np.sign(v.X)*(v.joint_p-.5))
    return dict(target=v.target.iloc[0],fraction=fraction,rows=len(v),margin=simple,
                history=hist,joint=joint,joint_minus_history=joint-hist,joint_minus_margin=joint-simple)


def main():
    z=pd.read_csv(OUT/"forecasts.csv")
    z["w"]=1/(z.n_donors+1)
    z=z[z.X!=0].copy()
    z["aligned"]=(z.X*z.W)>0
    z["margin"]=abs(z.X)*25
    assert np.all(z.history_x>0) and np.all(z.wing_w>0)
    z["band"]=pd.cut(z.margin,bins=[0,10,25,50,101],right=False,labels=["0-10","10-25","25-50","50-100"])
    rows=[compare(z,"all")]
    rows.extend(compare(g,str(f)) for f,g in z.groupby("band",observed=True))
    save(rows,"margin")
    out=[regression(z,"all",i) for i in range(3)]
    for label,v in [("one",z[z.n_donors==1]),("multiple",z[z.n_donors>1])]:
        out.append(regression(v,label,2))
    for f in sorted(z.target.unique()):
        out.append(regression(z[z.target!=f],"omit_forest_"+f,2))
    genus=z[KEY].apply(lambda s:s.str.split("_").str[0])
    for g in sorted(set(genus.a)|set(genus.b)):
        out.append(regression(z[(genus.a!=g)&(genus.b!=g)],"omit_genus_"+g,2))
    save(out,"adjusted")
    strata=[]
    for (f,band),u in z.groupby(["target","band"],observed=True):
        if u.aligned.nunique()!=2:
            continue
        v=compare(u,band)
        a=u.loc[u.aligned,"w"].sum()
        b=u.loc[~u.aligned,"w"].sum()
        strata.append(dict(target=f,**v,weight=a*b/(a+b)))
    s=pd.DataFrame(strata)
    save(s,"within_forest")
    print("same forest x margin band",s.target.nunique(),len(s),s.rows.sum(),
          np.average(s.difference,weights=s.weight))
    ref=[priority(v,f) for _,v in z.groupby("target") for f in (.5,.75,1.)]
    save(ref,"priority")
    print(pd.DataFrame(ref).groupby("fraction").mean(numeric_only=True).round(3).to_string())


if __name__=="__main__":
    main()
