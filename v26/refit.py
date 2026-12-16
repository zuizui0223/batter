"""Refit the primary scoring procedure after dropping each entire landscape."""
import pandas as pd
import numpy as np
from transfer import data, out, run

def jackknife():
    table=pd.read_csv(out/'transfer.csv')
    scores=table.query("case=='FL_AR' and penalty==1").set_index('weight')
    drops=[]
    for site in sorted(set(data.forest)):
        rows,_,_,_=run('without_site',['FL','AR'],(data.forest!=site).to_numpy(),1.)
        for row in rows:
            rec=dict(zip(table.columns,row))
            assert rec['forests']==13
            drops.append([site,rec['weight'],rec['dyads'],rec['records'],rec['gain'],rec['hit_plus_R']-rec['hit_base']])
    d=pd.DataFrame(drops,columns='omitted weight dyads records gain hit_delta'.split())
    for label,g in d.groupby('weight'):
        err=np.sqrt(len(g)-1)*g.gain.std(ddof=0)
        print(label, 'gain',scores.loc[label,'gain'],'range',g.gain.min(),g.gain.max(),'jackknife SE',err)
    d.to_csv(out/'refit.csv',index=False)

if __name__=='__main__':
    jackknife()
