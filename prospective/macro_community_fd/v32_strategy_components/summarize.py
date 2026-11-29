from pathlib import Path
import json, numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
out=json.loads((root/"component_scores.json").read_text())
rows=[]
for cohort, rec in out["cohorts"].items():
    for grain,test in rec["grains"].items():
        labels=out["columns"]
        T,A=np.array(test["T_A_equal_region"])
        deltas=T-A
        net=deltas[:12].sum()
        rlist=np.array(list(test["T_A_by_region"].values()))
        rgains=rlist[:,0]-rlist[:,1]
        for j,label in enumerate(labels):
            rows.append(dict(cohort=cohort, grain=int(grain),component=label,baseline_mse=T[j],calibrated_mse=A[j],
                             absolute_gain=deltas[j],relative_gain=deltas[j]/T[j] if T[j]>1e-14 else None,
                             share_of_net_gain=deltas[j]/net if j<15 else None,improved_regions=int((rgains[:,j]>1e-12).sum()),
                             regions=len(rlist)))
        strong=np.argsort(-deltas[:12])[:4]
        print(cohort,grain,round(net,6),[f'{labels[i]} {deltas[i]/net:.3f}' for i in strong],
              'components',np.round(deltas[12:15]/net,3),'unweighted improvement',(100*deltas[12:15]/T[12:15]).round(1))
        print('region pct',[(r,tuple(np.round(100*(s[0]-s[1])/np.maximum(s[0],1e-20),1)[12:15])) for r,d in test["T_A_by_region"].items() for s in [np.array(d)]])
pd.DataFrame(rows).to_csv(root/"component_gain.csv",index=False)
