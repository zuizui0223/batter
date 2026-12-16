"""Separate effects of changing the training versus evaluation record thresholds."""
from augment import refit,report,traits,I,J,data,out,near
import pandas as pd
import numpy as np

rows=[]
for v in ['AR','S','PF','Band','diet']:
    from augment import families
    h=traits[families[v]].notna().all(axis=1).values
    keep=h[I]&h[J]
    for train in [5,10]:
        model=refit(keep&(data.min_n.values>=train),families[v],1.,test_mask=keep&near)
        for test in [5,10]:
            r=report(model,model.min_n>=test)
            rows.append([v,train,test,*r[:5],r[7],r[8],r[9],r[10],r[13],r[17],r[18]])
s=pd.DataFrame(rows,columns=('model train test eligible taxa forests dyads records gain_forest gain_dyad '
                            'acc_R acc_added forests_improved corrected newly_wrong').split())
s.to_csv(out/'training.csv',index=False)
print(s.round(4).to_string(index=False))
