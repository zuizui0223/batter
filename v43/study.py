"""Eligibility and linear contrasts for named, congeneric partners (v43)."""
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import sqlite3
import zipfile
import base64
import io
import re

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PREV = HERE.parent / "v42"
DATA = PREV / "data"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
ARCHIVE = HERE.parent / "prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64"


def save(rows, name):
    pd.DataFrame(rows).to_csv(OUT / f"{name}.csv", index=False, float_format="%.12g", lineterminator="\n")


def join(items):
    return "|".join(sorted(items))


def load():
    x = pd.read_csv(DATA / "capture.csv").query("use").sort_values(["sp","forest","panel"]).reset_index(drop=True)
    raw = pd.read_csv(DATA / "pair_decisions_v09.csv")
    a = raw[(raw.method=="capture") & raw.landscape_id.isin(x.forest) & (raw.count_total>0)].copy()
    a = a.rename(columns={"taxon_key":"sp","landscape_id":"forest","panel_id":"panel"})
    flags = ["historical_name_collision","archive_zero_unverified","effort_ratio_alternatives","placement_issue"]
    x = x.merge(a[["sp","panel","upper_count","lower_count"]+flags], on=["sp","panel"], how="left", validate="1:1")
    assert (x.U==x.upper_count).all() and (x.L==x.lower_count).all()
    x["N"] = x.U+x.L
    x["y"] = 100*x.U/(x.U+x.r*x.L)
    assert len(x)==238 and x.N.sum()==9019 and x.sp.nunique()==82
    assert x.groupby("sp").genus.nunique().eq(1).all() and x.forest.nunique()==15
    d = pd.read_csv(DATA / "digits.csv").query("source_flag=='ok'").set_index("sp")
    x["wing"] = x.sp.map(np.log(d.LD3/d.LD5))
    assert (x.wing.notna()==x.digit_unflagged.eq(1)).all()
    x["guild"] = np.select([x.fruit>=50, x.plant<=0.2],["fruit","animal"],default="other")
    x["clean"] = x.archive_zero_unverified.eq(0) & x.effort_ratio_alternatives.isna() & x.placement_issue.isna()
    loc = pd.concat([pd.read_csv(DATA / f"locations_{tag}.csv") for tag in ("archive","supplement")]).set_index("landscape_id")
    assert loc.index.is_unique and set(loc.index)==set(x.forest)
    lat, lon = np.deg2rad(loc[["lat","lon"]].values.T)
    h = np.sin((lat[:,None]-lat)/2)**2 + np.cos(lat[:,None])*np.cos(lat)*np.sin((lon[:,None]-lon)/2)**2
    km = pd.DataFrame(12742*np.arcsin(np.sqrt(h)),index=loc.index,columns=loc.index)
    return x, a, km


def auxiliary():
    with zipfile.ZipFile(io.BytesIO(base64.b64decode(ARCHIVE.read_bytes()))) as z:
        db = sqlite3.connect(":memory:")
        try:
            db.deserialize(z.read("BatVerticalDB_v0.9_design.sqlite"))
            candidates = pd.read_sql_query("SELECT taxon_key,candidate_id FROM taxonomy_candidate_links",db)
            native = pd.read_sql_query("""
                SELECT n.landscape_id, n.view_id, n.taxon_original, r.analysis_gate
                FROM native_observations n JOIN representation_registry r ON n.view_id=r.view_id
                WHERE n.record_unit='capture_record' AND n.count>0
                AND n.landscape_id IN ('Amana','BDFFP')""",db)
        finally:
            db.close()
    aliases = defaultdict(set)
    for _, g in candidates.groupby("candidate_id"):
        for sp in g.taxon_key:
            aliases[sp].update(set(g.taxon_key)-{sp})
    def norm(value):
        return "_".join(re.sub(r"\([^()]*\)", " ", value.lower()).replace("_"," ").split())
    native["name"] = native.taxon_original.map(norm)
    assert set(native.query("landscape_id=='BDFFP'").analysis_gate)=={"quarantine_margin_conflict"}
    assert set(native.query("landscape_id=='Amana'").analysis_gate)=={"alternative_representation"}
    return aliases, {f:set(g.name) for f,g in native.groupby("landscape_id")}


X, RAW, KM = load()
ALIASES, NATIVE = auxiliary()
INFO = X.drop_duplicates("sp").set_index("sp")
LEGACY = set(RAW.sp[RAW.historical_name_collision==1].dropna())
BINARY = {f:set(g.sp.dropna()) for f,g in RAW.groupby("forest")}
COUNTS = RAW.groupby(["forest","sp"]).count_total.max().to_dict()


def flags(forest, partner):
    others = ALIASES[partner]
    names = others | {partner}
    return dict(partner_max_panel=int(COUNTS.get((forest,partner),0)),
                binary_alias=join(BINARY[forest] & others),
                annex=join(names & NATIVE.get(forest,set())) if forest=="Amana" else "",
                quarantined=join(names & NATIVE.get(forest,set())) if forest=="BDFFP" else "")


def allowed(q, mode):
    if mode=="threshold":
        return True
    if q["partner_max_panel"]>0:
        return False
    if mode=="binary":
        return True
    if q["binary_alias"] or q["annex"]:
        return False
    return not (mode=="cautious" and q["quarantined"])


def groups(data):
    # All eligible panels are indexed within forest, then within taxon. No pooling across forests.
    idx = {(s,f):dict(zip(g.panel,g.index)) for (s,f),g in data.groupby(["sp","forest"])}
    sites = {s:set(g.forest) for s,g in data.groupby("sp")}
    for genus,t in data.groupby("genus"):
        for a,b in combinations(sorted(t.sp.unique()),2):
            common = {}
            for f in sorted(sites[a] & sites[b]):
                panels = sorted(idx[a,f].keys() & idx[b,f].keys())
                if panels:
                    common[f] = {s:[idx[s,f][p] for p in panels] for s in [a,b]}
            if not common:
                continue
            alone = {s:{f:sorted(idx[s,f].values()) for f in sorted(sites[s]-sites[t])}
                     for s,t in [(a,b),(b,a)]}
            yield genus,a,b,common,alone,idx


def audit():
    records, candidates, aligned, counts = [], [], [], []
    for g,a,b,common,alone,idx in groups(X):
        wing = bool(INFO.loc[[a,b],"wing"].notna().all())
        row = dict(genus=g,a=a,b=b,wing=wing,legacy=bool({a,b} & LEGACY),both=len(common),joint=join(common))
        if wing:
            aligned.append([a,b,len(common),len(alone[a]),len(alone[b]),join(common),join(alone[a]),join(alone[b])])
        for suffix,s,t in [("a",a,b),("b",b,a)]:
            controls = {f:flags(f,t) for f in alone[s]}
            for f,q in controls.items():
                candidates.append(dict(focal=s,partner=t,wing=wing,forest=f,**q,retained=allowed(q,"main") and not row["legacy"]))
            for mode in ["threshold","binary","main","cautious"]:
                ok = [f for f,q in controls.items() if allowed(q,mode)]
                if mode in ("main","cautious") and row["legacy"]:
                    ok=[]
                row[mode+"_"+suffix] = len(ok)
                if mode=="main":
                    row["controls_"+suffix] = join(ok)
        records.append(row)
    old = pd.read_csv(PREV / "results/displacement_eligibility.csv",keep_default_na=False)
    pd.testing.assert_frame_equal(pd.DataFrame(aligned,columns=old.columns),old)
    data = pd.DataFrame(records)
    for label,base in [("all",data),("wings",data[data.wing])]:
        for mode in ["threshold","binary","main","cautious"]:
            z = base if mode in ["threshold","binary"] else base[~base.legacy]
            a,b = z[mode+"_a"],z[mode+"_b"]
            counts.append(dict(group=label,filter=mode,pairs=len(z),controls=int((a+b).sum()),
                               reciprocal=int(((a>=1)&(b>=1)).sum()),
                               reciprocal_replicated=int(((z.both>=2)&(a>=2)&(b>=2)).sum()),
                               directional_pairs=int(((z.both>=2)&((a+b)>0)).sum()),
                               directional_both_sides=int(((z.both>=2)&(a>0)&(b>0)).sum())))
    save(candidates,"control_audit")
    save(records,"eligibility")
    save(counts,"flow")


def avg(inds):
    # Coefficients acting on percentage points at the original taxon-by-panel rows.
    assert len(inds)>0
    vec = np.zeros(len(X))
    vec[inds] = 1 / len(inds)
    return vec


def anchors(s, t, joint, single, idx):
    # Keep panel support matched to that of the focal species at each end.
    jf, cf = X.at[joint[0],"forest"], X.at[single[0],"forest"]
    jpan = list(X.panel.iloc[joint])
    cpan = list(X.panel.iloc[single])
    others, delta = [], []
    excluded = ALIASES[s] | ALIASES[t] | LEGACY
    for other in sorted(INFO.index):
        if INFO.at[other,"genus"] == INFO.at[s,"genus"] or other in excluded:
            continue
        left, right = idx.get((other,jf),{}),idx.get((other,cf),{})
        if all(p in left for p in jpan) and all(p in right for p in cpan):
            others.append(other)
            delta.append(avg([left[p] for p in jpan])-avg([right[p] for p in cpan]))
    return others, np.mean(delta,axis=0) if delta else None


def design(*,mode="main",cut=5,omit=None,genus_out=None,cohort="all",orient="other",
           local=False,anchor=False,zero=False,clean=False,pooled=False,replicate=False):
    data = X[(X.N>=cut)&(X.forest!=omit)]
    if zero:
        data=data[data.archive_zero_unverified==0]
    if clean:
        data=data[data.clean]
    rows, changes, directions = [],[],[]
    panel_names = (X.panel.str.split("|",regex=False).str[1]+"/"+X.panel.str.split("|",regex=False).str[2]).to_numpy()
    y = X.y.to_numpy()
    for g,a,b,common,alone,idx in groups(data):
        if g==genus_out or (mode not in ("threshold","binary") and {a,b}&LEGACY):
            continue
        if cohort=="diet" and not (INFO.at[a,"guild"]==INFO.at[b,"guild"]!="other"):
            continue
        if cohort=="no_lituratus" and "artibeus_lituratus" in {a,b}:
            continue
        if (orient=="wing" or cohort=="wing") and INFO.loc[[a,b],"wing"].isna().any():
            continue
        if len(common)<(1 if orient=="wing" else 2):
            continue
        ctl = {s:{f:u for f,u in alone[s].items() if allowed(flags(f,t),mode)}
               for s,t in [(a,b),(b,a)]}
        if cohort=="reciprocal" and (not ctl[a] or not ctl[b]):
            continue
        for s,t in ((a,b),(b,a)):
            if not ctl[s] or (replicate and (len(ctl[s])<2 or len(common)<2)):
                continue
            def at(sp,f):
                return sorted(idx[sp,f].values()) if pooled else common[f][sp]
            for jf in common:
                other = sorted(set(common)-{jf})
                if orient=="wing":
                    direction=np.zeros(len(X))
                else:
                    direction=np.mean([avg(at(s,f))-avg(at(t,f)) for f in other],axis=0)
                for cf,single in ctl[s].items():
                    if local and KM.at[jf,cf]>1500:
                        continue
                    assert jf!=cf and cf not in other and jf not in other
                    joint = at(s,jf)
                    change = avg(joint)-avg(single)
                    names = []
                    if anchor:
                        names,ref = anchors(s,t,joint,single,idx)
                        if ref is None:
                            continue
                        change-=ref
                    rows.append(dict(genus=g,a=a,b=b,focal=s,partner=t,joint=jf,control=cf,
                                     donors=join(other) if orient=="other" else "",
                                     joint_panels=join(panel_names[joint]),
                                     n_joint=len(common),n_controls=len(ctl[s]),km=KM.at[jf,cf],
                                     y_joint=y[joint].mean(),y_control=y[single].mean(),
                                     n_anchors=len(names),anchor_keys=join(names),
                                     orientation=orient,wing_delta=INFO.at[s,"wing"]-INFO.at[t,"wing"]))
                    changes.append(change)
                    directions.append(direction)
    tab = pd.DataFrame(rows)
    if tab.empty:
        return tab,None,None
    # Each genus receives one vote. Then each pair, eligible focal side, joint forest, control.
    prior = []
    tab["weight"]=1.
    tab["pair"]=tab.a+" / "+tab.b
    for unit in ["genus","pair","focal","joint","control"]:
        divisor=tab.groupby(prior)[unit].transform("nunique") if prior else tab[unit].nunique()
        tab["weight"]/=divisor
        prior.append(unit)
    assert np.isclose(tab.weight.sum(),1)
    C,D = np.vstack(changes),np.vstack(directions)
    assert np.allclose(C.sum(axis=1),0) and np.allclose(D.sum(axis=1),0)
    for i,r in enumerate(tab.itertuples()):
        assert not set(X.forest.to_numpy()[D[i]!=0]) & {r.joint,r.control}
    return tab,C,D


def sign(z):
    return np.where(abs(z)<1e-10,0.,np.sign(z))


def evaluate(spec,y=None):
    tab,C,D = spec
    if y is None:
        y = X.y.to_numpy()
    z = tab.copy()
    if z.empty:
        return z
    z["reference_gap"]=D@y if z.orientation.iloc[0]=="other" else z.wing_delta
    z["direction"]=sign(z.reference_gap)
    z["change_pp"]=C@y
    z["away_pp"]=z.change_pp*z.direction
    return z


def reduce(z,keys):
    rows=[]
    for name,b in z.groupby(keys):
        record=dict(zip(keys,name if isinstance(name,tuple) else (name,)))
        record.update(n_pairs=b.pair.nunique(),sides=b[["focal","partner"]].drop_duplicates().shape[0],
                      joint_forests=b.joint.nunique(),control_forests=b.control.nunique(),
                      weight=b.weight.sum(),away_pp=np.average(b.away_pp,weights=b.weight))
        rows.append(record)
    return pd.DataFrame(rows)


def summary(label,z):
    if z.empty:
        return dict(scenario=label,pairs=0)
    a=reduce(z,["genus","pair"])
    u=reduce(z,["genus"])
    return dict(scenario=label,genera=len(u),positive_genera=int((u.away_pp>1e-10).sum()),pairs=len(a),
                positive_pairs=int((a.away_pp>1e-10).sum()),sides=a.sides.sum(),two_sided_pairs=(a.sides==2).sum(),
                focal_species=z.focal.nunique(),forests=len(set(z.joint)|set(z.control)),comparisons=len(z),
                ties=(z.direction==0).sum(),pair_mean_pp=a.away_pp.mean(),away_pp=z.weight@z.away_pp)
