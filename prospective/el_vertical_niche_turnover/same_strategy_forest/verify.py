"""Independent scalar replay of all primary dyads, plus alternative ridge algebra."""
from collections import defaultdict
from itertools import combinations
from statistics import mean
import io
import sqlite3
import subprocess
import tempfile
import zipfile
import numpy as np
import pandas as pd
from inputs import HERE,ROOT,ARCHIVE,DB_REV,PAIR,FIELDS,database
from trait_models import trait_table

def check():
    raw=subprocess.check_output(["git","-C",str(ROOT),"cat-file","blob",DB_REV+":"+ARCHIVE])
    with zipfile.ZipFile(io.BytesIO(raw)) as z,tempfile.TemporaryDirectory() as tmp:
        from pathlib import Path
        path=Path(tmp)/"v.sqlite"
        path.write_bytes(z.read("batter_vertical_db_v1.sqlite"))
        con=sqlite3.connect(path)
        try:
            assert con.execute("PRAGMA integrity_check").fetchone()==("ok",)
            records=con.execute("select forest,method,condition,species,low,high,effort_ratio from layer_counts where low+high>=5 and effort_ratio>0 order by species").fetchall()
        finally:
            con.close()
    st=pd.read_csv(HERE/"reported_strategy.csv").set_index("species")
    groups=defaultdict(dict)
    for forest,m,c,s,l,h,e in records:
        if s not in st.index: continue
        cap=min(1,30/(h+l))
        q=100/(1+e*(l*cap+.5)/(h*cap+.5))
        groups[m,forest,c,tuple(st.loc[s,FIELDS])][s]=q
    vals=defaultdict(lambda:defaultdict(list))
    for (m,f,c,_),g in groups.items():
        for a,b in combinations(sorted(g),2): vals[m,a,b][f].append(g[b]-g[a])
    means={k:{f:mean(v) for f,v in fs.items()} for k,fs in vals.items()}
    truth={(m,a,b,f):v for (m,a,b),fs in means.items() if len(fs)>=3 for f,v in fs.items()}
    out=pd.read_csv(HERE/"history_predictions.csv")
    assert len(truth)==len(out)
    for row in out.itertuples():
        key=(row.method,row.a,row.b)
        assert abs(truth[key+(row.forest,)]-row.delta)<1e-7
        other=[v for f,v in means[key].items() if f!=row.forest]
        assert len(other)==row.donors and abs(mean(other)-row.pred)<1e-7 and abs(mean(map(abs,other))-row.gap_pred)<1e-7
    # Direct source-table checks on both signs of the illustrative reversal.
    source=ROOT/"prospective/macro_community_fd/wing_call_transfer/sister_vertical_contact/field"
    for name,site,loc,hi,cond in [("itaya_table2","Rio_Itaya","pooled_low","pooled_high","pooled"),
                                   ("pinkaiti_table1","Pinkaiti","logged_low","logged_high","logged")]:
        table=pd.read_csv(source/(name+".csv")).set_index("species")
        for sp in ["Carollia perspicillata","Sturnira tildae"]:
            row=next(r for r in records if r[0]==site and r[2]==cond and r[3]==sp.lower().replace(" ","_"))
            assert (row[4],row[5])==(table.loc[sp,loc],table.loc[sp,hi])
    # Alternative parameterization: full 126-tip square root, including unobserved
    # tips as features, solved using augmented least squares rather than normal equations.
    fits=pd.read_csv(HERE/"trait_predictions.csv").query("setting=='primary' and penalty==1")
    arch=np.load(PAIR/"node_ages.npz")
    tip=list(arch["names"])
    L=np.linalg.cholesky(np.mean([1-a/a.max() for a in arch["ages_ma"]],axis=0))
    t=trait_table(database()[1],"db")
    ok=set(t.index)&set(tip)
    cols={"BM_mass":[0],"add_wing":[0,1],"add_voice":[0,2],"add_both":[0,1,2]}
    maxerr=0.
    for (m,a,b,f),batch in fits.groupby(["method","a","b","forest"]):
        # The feature design is compressed to training-active directions via SVD.
        rows=[(u,v,site,y) for (method,u,v),sites in means.items() if method==m and {u,v}<=ok
              and not {a,b}&{u,v} for site,y in sites.items() if site!=f]
        train=pd.DataFrame(rows,columns=["u","v","site","y"])
        active=sorted(set(train.u)|set(train.v))
        weights=1/train.site.map(train.site.value_counts()).to_numpy()
        scale=np.log(t.loc[active]).std(ddof=0).values
        z=(np.log(t.loc[train.v].values)-np.log(t.loc[train.u].values))/scale
        ze=np.log(t.loc[b]/t.loc[a]).values/scale
        u,v=[[tip.index(s) for s in train[k]] for k in ["u","v"]]
        phy=L[v]-L[u]
        _,sing,vt=np.linalg.svd(phy,full_matrices=False)
        V=vt[sing>1e-10].T
        for r in batch.itertuples():
            ix=cols[r.model]
            X=np.column_stack((z[:,ix],phy@V))
            xe=np.r_[ze[ix],(L[tip.index(b)]-L[tip.index(a)])@V]
            Xaug=np.vstack((np.sqrt(weights)[:,None]*X,np.eye(X.shape[1])))
            yaug=np.r_[np.sqrt(weights)*train.y,np.zeros(X.shape[1])]
            p=np.clip(xe@np.linalg.lstsq(Xaug,yaug,rcond=None)[0],-100,100)
            maxerr=max(maxerr,abs(p-r.pred))
            assert (len(active),train.site.nunique(),len(train))==(r.train_species,r.train_forests,r.train_rows)
    assert maxerr<1e-6
    print(f"SQLite replay {len(truth)} held pair-forests. Four original count comparisons and {len(fits)} independent trait fits passed. Max prediction difference {maxerr:.3g} pp.")

if __name__=="__main__":
    check()
