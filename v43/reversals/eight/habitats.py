"""Post hoc audit of two shared field surveys. Do not infer independent
habitat or seasonal effects from unmatched months or locations."""
import sys
from math import comb
from fractions import Fraction as F
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from changes import OUT,IN,HERE,eight,save
from check_eight import convolve,source,cell
sys.path.insert(0,str(HERE.parent))
from features import PRE,DATA

def habitat_tests():
    sites=pd.read_csv(IN/"amana.csv").set_index("species")
    _,panels=source(HERE)
    raw=next(g for (f,j),g in panels.items() if f=="Amana")
    subsets={"all":["tf_high","tf_low","var_low","iga_low"],"terra":["tf_high","tf_low"],
             "floodplain":["var_low","iga_low"],"all_low":["tf_low","var_low","iga_low"],
             "terra_high":["tf_high"],"terra_low":["tf_low"],"varzea_low":["var_low"],"igapo_low":["iga_low"]}
    def get(s,which):
        a=sites.loc[s]
        u,l=[int(sum(a[k+"_"+side] for k in subsets[which])) for side in ["U","L"]]
        if which=="all":assert raw[s][:3]==(u,l,.3)
        return (u,l,.3,0)
    def share(z):
        return 100*z[0]/(z[0]+z[1]*z[2]) if z[0]+z[1] else np.nan
    rows=[]
    for r in eight().itertuples():
        if "Amana" not in r.donors.split("|")+[r.target]:continue
        for name in subsets:
            a,b=get(r.high,name),get(r.low,name)
            valid=min(sum(a[:2]),sum(b[:2]))
            prob=convolve([(a,F(1)),(b,F(-1))],24576,.5)[0] if valid else np.nan
            rows.append(dict(case=r.case,habitat=name,high=r.high,low=r.low,high_upper=a[0],high_lower=a[1],
                low_upper=b[0],low_lower=b[1],high_share=share(a),low_share=share(b),gap=share(a)-share(b),
                min_n=valid,eligible=int(valid>=5),p_high_above=prob))
    z=save(rows,"amana")
    print(z.query("case==8").round(4).to_string(index=False))
    # Exact common odds ratio check for the only pair involving S. bilineata
    # with >=5 of each species in both habitats. Condition on both margins at
    # each habitat and on the sum of high-species upper captures across them.
    tests=[]
    for terra in ["terra","terra_low"]:
      for k,g in z.groupby("case"):
        g=g.set_index("habitat")
        a,b=g.loc[terra],g.loc["floodplain"]
        if min(a.min_n,b.min_n)<5:continue
        def poly(q):
            x,y=q.high_upper+q.high_lower,q.low_upper+q.low_lower
            m=q.high_upper+q.low_upper
            return {j:comb(x,j)*comb(y,m-j) for j in range(max(0,m-y),min(x,m)+1)}
        pa,pb=poly(a),poly(b)
        p={x:v*pb.get(a.high_upper+b.high_upper-x,0) for x,v in pa.items()}
        mass=sum(v for v in p.values() if v<=p[a.high_upper])/sum(p.values())
        odds=lambda r:r.high_upper*r.low_lower/(r.high_lower*r.low_upper) if r.high_lower*r.low_upper else float("inf")
        def test(role):
            return fisher_exact([[r[role+"_upper"],r[role+"_lower"]] for r in (a,b)]).pvalue
        tests.append(dict(case=k,comparison=terra,odds_terra=odds(a),odds_floodplain=odds(b),p_common_odds=mass,
                          p_high_habitat=test("high"),p_low_habitat=test("low")))
    print(save(tests,"amana_exact").round(5))
    # Use source G=I, including two cf. identifications and small counts
    # reported by the original investigators. Not used in species-level models.
    raw=pd.read_csv(DATA/"pair_decisions_v09.csv")
    v=raw[(raw.landscape_id=="Mocoa")&(raw.method=="capture")].copy()
    v["taxon"]=v.pair_id.str.split("|").str[-1]
    insects={"nyctinomops_cf_laticaudatus","neoeptesicus_cf_orinocensis","myotis_nigricans",
             "molossus_pretiosus","molossus_rufus"}
    v["class"]=np.select([v.taxon=="myotis_nigricans",v.taxon=="carollia_perspicillata",v.taxon.isin(insects)],
                         ["focal_insect","focal_fruit","other_insect"],default="other_noninsect")
    raw=v.groupby("class").agg(taxa=("taxon","size"),lower=("lower_count","sum"),upper=("upper_count","sum"))
    assert raw.lower.sum()==92 and raw.upper.sum()==89 and raw.loc["other_insect","lower"]==22
    save(raw.reset_index(),"mocoa")
    food=pd.read_csv(IN/"salto.csv")
    u=pd.read_csv(OUT/"cells.csv").query("site=='SaltoMorato'").merge(food,left_on="species",right_on="sp",validate="1:1")
    assert len(u)==2 and (u.high==u.Ficus+u.Cecropia).all() and (u.low==u.Solanum+u.Vismia+u.Piper).all()
    np.testing.assert_allclose(u.score,u.high/(u.high+u.low))
    save(u[["case","species","site","upper","lower","share","high","low","score"]],"diet")
    cell.cache_clear()

def fruit():
    raw=pd.read_csv(DATA/"capture.csv")
    names=pd.read_csv(PRE/"inputs/coverage.csv").set_index("taxon_key").canonical.to_dict()
    raw["species"]=raw.sp.replace(names)
    g=pd.read_csv(HERE.parent/"inputs/guild.csv").drop_duplicates("sp").set_index("sp").detail
    pc=pd.concat([pd.read_csv(IN/k) for k in ["paracou.csv","fruit_more.csv"]]).set_index("species")
    focal=set(eight().high)|set(eight().low)
    aa,pp=[raw[raw.forest==f].set_index("species") for f in ("Amana","Paracou")]
    assert aa.index.is_unique and pp.index.is_unique
    results=[]
    for k in sorted(set(aa.index)&set(pp.index)):
        a,b=aa.loc[k],pp.loc[k]
        if not (g.get(k)=="fruit" or a.fruit>50):continue
        h=pc.loc[k]
        assert h.upper_road+h.upper_swamp+h.upper_treefall==b.U
        assert h.loc["ground_dry":"ground_puddle"].sum()==b.L+int(k=="rhinophylla_pumilio")
        lp=h.loc["ground_dry":"ground_treefall"].sum()
        up=h.upper_swamp+h.upper_treefall
        for mode,u,l,e in [("all",b.U,b.L,b.r),("primary",up,lp,772/18625),
                           ("primary_no_harp",up,lp-h.ground_harp_included,772/18625)]:
            if u+l<5:continue
            s=100*a.U/(a.U+a.r*a.L)
            t=100*u/(u+e*l)
            left=(a.U,a.L,a.r,0)
            right=(u,l,e,0)
            prob=convolve([(left,F(1)),(right,F(-1))],24576,.5)[0]
            results.append(dict(species=k,mode=mode,prior_detail=g.get(k),diet_fruit=a.fruit,
                  focal=int(k in focal),lure_warning=h.ground_lure_warning,
                  A_U=a.U,A_L=a.L,A_r=a.r,P_U=u,P_L=l,P_r=e,
                  Amana=s,Paracou=t,delta=t-s,p_lower=prob))
    r=save(results,"fruit")
    rows=[]
    for mode,v in r.groupby("mode"):
        for label,u in [("all",v),("unselected",v[v.focal==0]),("unselected_no_lure",v[(v.focal+v.lure_warning)==0]),
                        ("previous_guild",v[v.prior_detail=="fruit"])]:
            # Equal species. Count uncertainty conditional on the two selected
            # locations and sampling design. Does not model differential bias.
            rng=np.random.default_rng(20261218)
            changes=[]
            for row in u.itertuples():
                def draw(U,L,r):
                    p=rng.beta(U+.5,L+.5,100000)
                    return 100*p/(p+r*(1-p))
                changes.append(draw(row.P_U,row.P_L,row.P_r)-draw(row.A_U,row.A_L,row.A_r))
            x=np.mean(changes,axis=0)
            rows.append(dict(mode=mode,sample=label,n=len(u),lower=int((u.delta<0).sum()),
                mean=u.delta.mean(),median=u.delta.median(),posterior_mean_lo=np.quantile(x,.025),
                posterior_mean_hi=np.quantile(x,.975),p_mean_lower=np.mean(x<0),individually_95=(u.p_lower>=.95).sum()))
    print(save(rows,"fruit_summary").round(4).to_string(index=False))

if __name__=="__main__":
    habitat_tests()
    fruit()
