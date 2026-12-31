from split import *
out=[]
for label,d in [('main',panel()),('n10',panel(cut=10)),('ten',panel('ten')),('unfiltered',repeated(c.dropna(subset=['guild']).merge(e.query('label=="main"'),on='forest')))]:
 h=data(d.reset_index(drop=True))
 h=h[h.stable].copy()
 a,b=ends(h,'stable')
 h['up']=a*h.direction;h['down']=b*h.direction
 h['delta']=h.up+h.down
 h['diff']=h.up-h.down
 for sample,j in [('all',h),('narrow',h[h.delta>0]),('reference',h[(h['rank']!=0)&(h.delta>0)])]:
  for unit,groups in [('none',['']),('forest',sorted(set(j.forestA)|set(j.forestB))),('species',sorted(set(j.bat1)|set(j.bat2)))]:
   for k in groups:
    y=j[(j.forestA!=k)&(j.forestB!=k)&(j.bat1!=k)&(j.bat2!=k)]
    w=weights(y);up=w@y.up;down=w@y.down
    out.append([label,sample,unit,k,y.pair.nunique(),len(y),up,down,up-down,up/(up+down) if sample!='all' else np.nan])
r=pd.DataFrame(out,columns='case sample unit omitted pairs n lower_up upper_down asymmetry lower_fraction'.split());r.to_csv('influence.csv',index=False)
print(r.query('case=="main"').groupby(['sample','unit'])[['asymmetry','lower_fraction']].agg(['min','max']).round(3))
s=pd.read_csv('stable.csv');t=s.groupby(['forestA','forestB']).agg(n=('bat1','size'),lo=('lower_up','mean'),up=('upper_down','mean'),compression=('compression','mean')).reset_index()
t.to_csv('forests.csv',index=False)
print(t.nlargest(6,'n').round(3))
