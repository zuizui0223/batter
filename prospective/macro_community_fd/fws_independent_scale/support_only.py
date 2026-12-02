"""Outcome-blind source and native-grid upper bound before climate/LC100.
Never export coordinates, label rows, or route identifiers."""
import importlib.util,json
from pathlib import Path
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("fws_frozen_scale",HERE/"run.py")
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
OUT=Path("fws_scale_support_only.json")
def write(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("FWS_SUPPORT_ONLY="+json.dumps(o,allow_nan=False),flush=True)
def main():
    out={"status":"START","scope":"necessary upper bound before CHELSA and LC100; no ecological fit"}
    write(out)
    try:
        d=m.legacy["source_rows"]()
        out["source_attrition"]=m.legacy["R"]["source_attrition"]
        assert out["source_attrition"][-1]["rows"]==9975
        p=json.loads((m.PARENT/"FWS_COARSE_PROFILE_DIAGNOSTIC_RECEIPT_V1.json").read_text())
        taxa=sorted(v["species"] for v in p["forest_comparison_support"]["taxon_support"] if v["eligible"])
        assert len(taxa)==9
        d=d[d.species.isin(taxa)].copy()
        u=d[m.K].drop_duplicates().sort_values(m.K).reset_index(drop=True)
        coords=u.to_numpy(int)
        out["source"]={"fixed_taxa":taxa,"calls":len(d),"unique_1km_receiver_cells":len(u),
                       "routes":int(d.Location_ID.nunique()),"events":int(d.Event_ID.nunique()),
                       "gps_time_le1s_calls":int(d.gps_seconds.abs().le(1).sum())}
        native=m.scale.fetch_gvsm(coords,out);arr=m.scale.integrate(coords,native,out);del native
        valid=np.isfinite(arr[1][0])&np.isfinite(arr[1][1])
        p0=m.make_pairs(d.merge(u.loc[valid],on=m.K,validate="many_to_one"),coords,taxa)
        masks={}
        for g in m.GRAINS:
            valid&=np.isfinite(arr[g][0])&np.isfinite(arr[g][1])
            mask=valid[p0["ca"]]&valid[p0["cb"]]
            masks[str(g)]={"supported_receiver_cells":int(valid.sum()),"pair_upper_bound":m.support(p0,mask),
                          "gps1s_pair_upper_bound":m.support(p0,mask&p0["near"])}
        out["nested_support_upper_bounds"]=masks
        out["status"]="COMPLETE_SUPPORT_ONLY";write(out)
    except Exception as e:
        out.update(status="STOP",error_type=type(e).__name__,error=str(e)[:180].replace("https://","[remote]/"));write(out);raise
    finally:m.legacy["src"].P.unlink(missing_ok=True)
if __name__=="__main__":main()
