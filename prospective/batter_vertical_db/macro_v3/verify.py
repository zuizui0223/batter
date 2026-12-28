"""Independent checks of source preservation, memberships, field support and GLS."""
import argparse
from io import BytesIO
from itertools import combinations
from pathlib import Path
import sqlite3
from zipfile import ZipFile

import numpy as np
import pandas as pd

from analyse import HERE


def check(dbpath,cache,results):
    with sqlite3.connect(dbpath) as db, sqlite3.connect(HERE.parent/"batter_vertical_db_v2.sqlite") as old:
        assert db.execute("PRAGMA integrity_check").fetchone()==("ok",)
        assert not db.execute("PRAGMA foreign_key_check").fetchall()
        assert db.execute("pragma user_version").fetchone()==(3,)
        for name, in old.execute("select name from sqlite_master where type='table'"):
            assert db.execute(f'SELECT * FROM "{name}" ORDER BY rowid').fetchall()==old.execute(f'SELECT * FROM "{name}" ORDER BY rowid').fetchall()
        with ZipFile(cache/"15909063358.zip") as z:
            ranges=np.load(BytesIO(z.read("all_bat_range_cache.npz")))
            names=ranges["names"]
            packed=ranges["packed"]
            rbits={name:int.from_bytes(row.tobytes(),"big") for name,row in zip(names,packed)}
        taxa=pd.read_sql("select * from map_strategy order by species",db)
        for_set=set(z[0] for z in db.execute("select parent_id from foliage_parent"))
        cells=packed.shape[1]*8
        forest=sum(1 << (cells-1-x) for x in for_set)
        observed=pd.read_csv(results/"global_overlap.csv").query("null == 'family'").set_index("domain")
        eq=(taxa.groupby(["stratum","plant","vertebrate","invertebrate"]).indices.values())
        count=[0,0,0]
        for group in eq:
            for a,b in combinations(taxa.species.iloc[group],2):
                shared=rbits[a]&rbits[b]
                count[0]+=int(bool(shared))
                count[1]+=int(shared.bit_count()>=3)
                count[2]+=int(bool(shared&forest))
        assert count==observed.loc[["global_1","global_3","forest_1"],"overlap_same_pairs"].tolist()
        assert not db.execute("""select 1 from map_grid g where mapped_richness!=(select count(*) from map_membership m
                           where m.parent_id=g.parent_id) limit 1""").fetchall()
        assert not db.execute("""select 1 from foliage_parent p where native_count != (select count(*) from foliage_native n
                           where n.parent_id=p.parent_id and n.region=p.region) limit 1""").fetchall()
        assert db.execute("""select max(abs(h-actual)) from (select p.mean_foliage_height h,avg(n.foliage_center_m) actual from foliage_parent p join foliage_native n on p.parent_id=n.parent_id and p.region=n.region group by p.parent_id)""").fetchone()[0]<1e-10
        with ZipFile(cache/"gedi_absolute_profiles.zip") as z:
            n=np.load(BytesIO(z.read("gedi_absolute_profiles.npz")))
            for i in [0,741,89368,len(n["row"])-1]:
                rr,cc=int(n["row"][i]),int(n["col"][i])
                b=db.execute("select pavd,shots from foliage_native_band where row=? and col=? order by height_lo_m",(rr,cc)).fetchall()
                assert np.array_equal(np.array(b)[:,0],n["mean_PAVD"][i])
                assert np.array_equal(np.array(b)[:,1],n["count"][i])
        assert db.execute("select count(*) from foliage_native_band").fetchone()==(2677776,)
        assert db.execute("select stratum,sum(count) from san_rafael_capture group by stratum order by stratum").fetchall()==list(zip("ABCD",[100,153,111,84]))
        # Repeat panel-level species joins in SQL, independently of Python grouping.
        sql="""WITH r AS (SELECT * FROM layer_counts WHERE records>=5 AND counts_missing=0 AND effort_ratio>0),
           dyads AS (SELECT a.species x,b.species y,count(distinct a.forest) forests FROM r a JOIN r b
              ON a.panel_id=b.panel_id AND a.species<b.species GROUP BY 1,2)
           SELECT x,y,forests from dyads join map_strategy s on x=s.species join map_strategy t on y=t.species
           where (s.stratum,s.plant,s.vertebrate,s.invertebrate)=(t.stratum,t.plant,t.vertebrate,t.invertebrate)"""
        supported=[k for a,b,k in db.execute(sql) if rbits[a]&rbits[b]]
        bridge=pd.read_csv(results/"field_map_bridge.csv").query("min_records==5 and range_support=='mapped' and strategy=='same'").sort_values("min_survey_forests")
        assert [len(supported),sum(k>=3 for k in supported)]==bridge.field_supported_pairs.tolist()
        d=pd.read_csv(results/"exposure_model_species.csv").sort_values("taxon_id")
        idx=pd.Index(d.taxon_id)
        correl=pd.read_sql("select taxon_a,taxon_b,bm_correlation from map_phylo",db)
        p,q=idx.get_indexer(correl.taxon_a),idx.get_indexer(correl.taxon_b)
        ok=(p>=0)&(q>=0)
        mat=np.empty((len(d),len(d)))
        mat[p[ok],q[ok]]=mat[q[ok],p[ok]]=correl.bm_correlation[ok]
        by_region=pd.read_sql("""select m.taxon_id,p.region,count(*) n,avg(p.mean_foliage_height) mu
            from map_membership m join foliage_parent p using(parent_id) group by 1,2""",db)
        nums=by_region.pivot(index="taxon_id",columns="region",values="n").reindex(idx).fillna(0)
        frac=nums.div(nums.sum(axis=1),axis=0)
        mu=by_region.pivot(index="taxon_id",columns="region",values="mu").reindex(idx).fillna(0)
        y=(frac*mu).sum(axis=1)
        assert np.allclose(y,d.observed_foliage_m,atol=5e-8,rtol=0)
        design=np.column_stack([np.ones(len(d)),np.log2(d.mass),frac.iloc[:,:-1],np.log2(d.ar),np.log2(d.pf)])
        inv_x=np.linalg.solve(mat,design)
        est=np.linalg.solve(design.T@inv_x,inv_x.T@y)
        fitted=pd.read_csv(results/"exposure_models.csv").iloc[0]
        assert np.allclose(est[-2:],[fitted.ar_m_per_doubling,fitted.pf_m_per_doubling],atol=1e-7)
    print("Verified v2 tables, source range bits, parent richness and native counts, native bands, capture margins, field bridge and GLS coefficients.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("database",type=Path)
    p.add_argument("cache",type=Path)
    p.add_argument("--results",type=Path,default=HERE/"results")
    args=p.parse_args()
    check(args.database,args.cache,args.results)
