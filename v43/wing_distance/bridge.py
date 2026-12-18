"""Independent check of the v45 cohort and a tied-forest alternative. Stdlib only."""
import argparse
from collections import defaultdict
from csv import DictReader
from fractions import Fraction
from itertools import combinations, product
from math import log, exp
from pathlib import Path
from statistics import mean

def read(path):
    with path.open(newline="", encoding="utf-8") as f:
        yield from DictReader(f)

def sign(x):
    return (x > 0) - (x < 0)

def same(a,b):
    assert abs(float(a)-float(b))<1e-8, (a,b)

def rebuild(here):
    names, ratio = {}, {}
    for r in read(here/"inputs/coverage.csv"):
        if r["v42"]:
            s = names[r["taxon_key"]] = r["canonical"]
            assert ratio.setdefault(s, Fraction(r["v42"])) == Fraction(r["v42"])
    panels = defaultdict(dict)
    forest, efforts = {}, {}
    clean = matched = 0
    for r in read(here.parents[1]/"v42/data/pair_decisions_v09.csv"):
        if r["method"]!="capture" or r["absolute_effort_ratio_conflict"]!="0":
            continue
        if r["landscape_id"] in ("Pinkaiti","Catuaba","Tolima","PedrasGrandes"):
            continue
        if not all(r[k]=="1" for k in ("paired_counts_known","binomial_archive_key","effort_ratio_consistent")):
            continue
        u,l,n,e = [Fraction(r[k]) for k in ("upper_count","lower_count","count_total","effort_ratio")]
        if n<5 or e<=0:
            continue
        clean+=1
        if r["taxon_key"] not in names:
            continue
        a,p = names[r["taxon_key"]],r["panel_id"]
        assert a not in panels[p] and u+l==n
        assert forest.setdefault(p,r["landscape_id"])==r["landscape_id"]
        assert efforts.setdefault(p,e)==e
        panels[p][a] = (100*u/(u+e*l),n,u)
        matched+=n
    print("capture rows, trait rows, detections, species, panels, forests", clean,
          sum(map(len,panels.values())), matched, len(set().union(*panels.values())),len(panels),len(set(forest.values())))
    pair=defaultdict(lambda: defaultdict(list))
    n=ties=0
    for p,block in panels.items():
        for a,b in combinations(sorted(block),2):
            ya,na,ua=block[a]
            yb,nb,ub=block[b]
            assert sign(ya-yb)==sign(ua*nb-ub*na)
            pair[a,b][forest[p]].append((sign(ya-yb),ya-yb,min(na,nb)))
            n+=1
            ties+=ya==yb
    print("panel comparisons, ties, unique pairs, pair x forests",n,ties,len(pair),sum(map(len,pair.values())))
    return ratio,pair

def calculate(ratio,pair,voting):
    result={}
    for (a,b),by_forest in pair.items():
        diff=ratio[a]-ratio[b]
        direction=sign(diff)
        assert direction
        forest={}
        for f,obs in by_forest.items():
            raw,gap,n=zip(*obs)
            v=mean(raw)
            if voting and not v:
                continue
            forest[f]=([sign(v)] if voting else raw,mean(gap),mean(n))
        if len(forest)<2:
            continue
        rows={}
        for f,g in combinations(sorted(forest),2):
            p,h1,n1=forest[f]
            q,h2,n2=forest[g]
            correct=mean([int(i==j==direction) for i,j in product(p,q)])
            opposite=mean([int(i==j==-direction) for i,j in product(p,q)])
            tie=mean([int(i*j==0) for i,j in product(p,q)])
            stable=(1+mean(p)*mean(q))/2
            same(correct+opposite+tie/2,stable)
            rows[f,g]=(stable,correct,opposite,tie,log(min(n1,n2)),(abs(h1)+abs(h2))/2,abs(h1-h2))
        fields="stable both_correct both_opposite tie log_n mean_gap gap_change".split()
        result[a,b]=dict(zip(fields,map(mean,zip(*rows.values()))), delta=abs(diff), forests=len(forest),
                         forest_pairs=len(rows),log_delta=abs(log(ratio[a]/ratio[b])), links=rows)
    ordered=sorted(result,key=lambda k:result[k]["delta"])
    for i,ab in enumerate(ordered):
        q=1+sum(4*i>j*(len(ordered)-1) for j in (1,2,3))
        if i and result[ordered[i-1]]["delta"]==result[ab]["delta"]:
            assert q==result[ordered[i-1]]["quartile"]
        result[ab]["quartile"]=q
    return result

def report(label,result):
    obs=list(result.values())
    x=mean(r["delta"] for r in obs)
    slope=10*sum((r["delta"]-x)*r["stable"] for r in obs)/sum((r["delta"]-x)**2 for r in obs)
    print(label, "pairs, species, forest links, forests, mean score, pp per .1",len(obs),len(set().union(*result)),
          sum(r["forest_pairs"] for r in obs),len(set().union(*(set().union(*r["links"]) for r in obs))),
          100*mean(r["stable"] for r in obs),slope)
    print("quartile pairs 3plus min max stable both_correct both_opposite any_tie gap gap_change")
    for i in range(5):
        z=[r for r in obs if not i or r["quartile"]==i]
        print(i,len(z),sum(r["forests"]>=3 for r in z),min(float(r["delta"]) for r in z),
              max(float(r["delta"]) for r in z),*[round(float(mean(r[k] for r in z)),10)
              for k in "stable both_correct both_opposite tie mean_gap gap_change".split()])
    return slope

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",nargs="?",type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument("--v45",type=Path)
    parser.add_argument("--turnover",type=Path)
    arg=parser.parse_args()
    ratio,pairs=rebuild(arg.folder.resolve())
    voted=calculate(ratio,pairs,True)
    panel=calculate(ratio,pairs,False)
    report("v45",voted)
    report("panels",panel)
    if arg.v45:
        old={(r["a"],r["b"]):r for r in read(arg.v45)}
        assert old.keys()==voted.keys()
        for ab,r in voted.items():
            for key,value in r.items():
                if key not in ("tie","links"):
                    same(old[ab][key],value)
        print("PASS v45",len(old),"pairs")
    if arg.turnover:
        prior={}
        for r in read(arg.turnover):
            if not r["wing_a"]:
                continue
            a,b=r["pair"].split(" / ")
            same(exp(float(r["wing_a"])),ratio[a])
            same(exp(float(r["wing_b"])),ratio[b])
            key=tuple(r["link"].split(" / "))
            same(r["score"],100*panel[a,b]["links"][key][0])
            prior[a,b]=panel[a,b]
        print("PASS turnover",len(prior),"pairs")
        report("old coverage",calculate(ratio,{k:pairs[k] for k in prior},False))
        print("Added species",sorted(set().union(*panel)-set().union(*prior)))
        print("New pairs",len(panel.keys()-prior.keys()),"Dropped by voting",len(panel.keys()-voted.keys()))
    current={(r["a"],r["b"]):r for r in read(arg.folder/"results/pairs.csv")}
    assert current.keys()==panel.keys()
    for ab,r in panel.items():
        same(current[ab]["score"],r["stable"]*100)
        for key in ["delta","forests","quartile"]:
            same(current[ab][key],r[key])
    assert len(panel)==287 and len(voted)==266
    print("PASS all current pair means and wing distances")
    return voted,panel

if __name__=="__main__":
    main()
