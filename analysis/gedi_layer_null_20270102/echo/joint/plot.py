import matplotlib.pyplot as plt,numpy as np,pandas as pd
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(10.5,4.9))
d=pd.read_csv('effects.csv').query("model=='main'").set_index('metric')
keys=['density','run5','open5','order5','run10','run15']
def dots(ax,z,pos):
 for j,r in enumerate(z.itertuples()):
  color='#00776a' if j==pos else '#536784'
  ax.plot([r.lo*100,r.hi*100],[j,j],lw=1.8,c=color)
  ax.scatter(r.three*100,j,s=34,c=color,zorder=3)
 ax.axvline(0,ls=':',lw=1,c='black')
 ax.set_ylim(len(z)-.4,-.6)
dots(a,d.loc[keys],1)
a.set_yticks(range(6),['Plant density','Shorter runs (0.05)','Less open space','Run order residual','Shorter runs (0.10)','Shorter runs (0.15)'])
a.set_title('A   Joint response to clutter',loc='left',weight='bold')
a.set_xlabel('Three-way coefficient (percentage points)')
s=pd.read_csv('slopes.csv').rename(columns={'slope':'three'})
dots(b,s,2)
b.set_yticks(range(3),['High (Q3)','Median','Low (Q1)'])
b.set_ylabel('Digit III / V ratio')
b.set_title('B   Shorter echo overlap × clutter',loc='left',weight='bold')
b.set_xlabel('Conditional slope (percentage points)')
fig.subplots_adjust(left=.17,right=.97,top=.81,bottom=.26,wspace=.50)
fig.text(.05,.935,'Does a short echo overlap reinforce the effect of a low wing digit ratio?',fontsize=14,weight='bold')
fig.text(.05,.055,'20 forests  /  67 species  /  15,588 GEDI footprints.  Positive values in A support reinforcement. B uses the 0.05 run threshold.\nPoints show changes in upper-layer use per standardized interaction. Bars show approximate 95% forest jackknife intervals.',fontsize=8.5)
fig.savefig('EchoWing.pdf')
