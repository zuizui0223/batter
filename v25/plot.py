from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
p=Path(__file__).resolve().parent
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'none','svg.hashsalt':'BatVerticalDB25','axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,'axes.edgecolor':'#b5bfc6','text.color':'#183443','xtick.color':'#385461','ytick.color':'#183443'})
fig,(a,b)=plt.subplots(1,2,figsize=(11.5,5.2))
fig.subplots_adjust(left=.175,right=.96,wspace=.74,bottom=.25,top=.72)
fig.text(.02,.91,'Digit proportions predict upper-stratum capture ranks',fontsize=18,weight='bold')
fig.text(.02,.84,'Relative upper-stratum capture fractions   /   Forests weighted equally within each analysis',fontsize=11)
s=pd.read_csv(p/'scores.csv').query('case=="main" and task=="direction"').set_index('model')
e=pd.read_csv(p/'expanded.csv').set_index('subset')
c=pd.read_csv(p/'composition.csv').set_index('subset')
for ax,title,labels,values in [
(a,'A   Held-out forest and genera',['Digit proportions','Forearm + aspect ratio','Peak frequency','Diet composition','All four groups'],s.loc[['D','W','A','F','DWAF'],'accuracy'].values),
(b,'B   Third-to-fifth digit ratio',['All pairs (455)','Other pairs (408)','Diet overlap ≥70% (102)','Same genus (15)','≥10 captures each (273)'],[e.loc['all','equal_forest'],e.loc['new_dyads','equal_forest'],c.loc['diet70','equal_forest'],c.loc['same_genus','equal_forest'],e.loc['n10','equal_forest']])]:
    ax.set_title(title,loc='left',weight='bold',pad=16,fontsize=12)
    ax.set(xlim=(30,95),ylim=(-.55,4.55),yticks=range(5),yticklabels=labels[::-1],xticks=[30,50,70,90],xlabel='Correct ordering (%)')
    ax.axvline(50,color='#879ba4',lw=1,ls='--');ax.tick_params(axis='y',length=0)
    for i,val in enumerate(values):
        y=4-i
        color='#00796c' if ax==b or i==0 else '#466887'
        ax.plot([50,100*val],[y,y],color=color,lw=2)
        ax.scatter(100*val,y,s=50,color=color)
        ax.text(max(52.5,100*val+2.4),y,f'{100*val:.1f}',va='center',weight='bold')
fig.text(.02,.085,'A   47 repeated pairs in 9 forests. Each prediction excludes the focal forest and both focal genera.',fontsize=9)
fig.text(.02,.04,'B   Exploratory rule in 14 forests. Counts are distinct species pairs. Subsets overlap. The dashed line marks 50%.',fontsize=9)
fig.savefig(p/'rank.svg',metadata={'Date':None})
fig.savefig('/tmp/v25.png',dpi=95)
