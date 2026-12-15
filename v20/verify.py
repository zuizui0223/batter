from pathlib import Path
import pandas as pd,numpy as np
o=Path(__file__).resolve().parent
for name,row in pd.read_csv(o/'summary.csv',index_col=0).iterrows():
    d=pd.read_csv(o/(name+'.csv'))
    assert (d.f!=d.g).all() and d.jac.between(0,1).all()
    h=d.assign(xx=d.jac**2,xy=d.jac*d.gap).groupby(['pair','link'])[['jac','gap','xx','xy']].mean()
    assert h.groupby(level=0).size().min()>=3
    u=h.groupby(level=0).mean()
    def avg(x):return x.groupby(level=0).mean().mean()
    beta=.1*(u.xy-u.jac*u.gap).mean()/(u.xx-u.jac**2).mean()
    assert np.isclose(beta,row.beta,atol=1e-10)
    levels=pd.read_csv(o/'levels.csv')
    assert np.allclose(levels[levels.set==name].observed,avg(h.gap))
    print(name,round(beta,5),round(avg(h.gap),5))
