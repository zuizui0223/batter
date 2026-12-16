from samples import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ink='#162f42';sea='#00796f';amber='#ce6326';note='#496071';grid='#dce5e9'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':ink,'axes.spines.top':False,
'axes.spines.right':False,'axes.edgecolor':'#b2c4ca','axes.labelcolor':note,'xtick.color':note,'ytick.color':note,
'svg.hashsalt':'bat-v28','svg.fonttype':'none'})
fig=plt.figure(figsize=(11.8,7.3),facecolor='white')
def label(x,y,s,size=11,b=False,color=ink,**kw):
    fig.text(x,y,s,ha='left',va='center',fontsize=size,fontweight='bold' if b else 'normal',color=color,**kw)
label(.062,.945,'BAT VERTICAL DB    /    REPEATED SURVEYS',10,True,sea)
label(.062,.878,'Species can retain their order as gaps narrow',22,True)
label(.062,.818,'Each point is a species pair. Below the diagonal, gaps are smaller at high water (A) or in 1997 (B).',11,False,note)
for idx,(fn,title,xlab,ylab) in enumerate([(amana,'A   Amanã  ·  2007','Low water','High water'),(tai,'B   Taï  ·  October–December','1996','1997')]):
    data,r=fn()
    x,y=map(pairdiff,metrics(data,r))
    loc=.101+.479*idx
    ax=fig.add_axes([loc,.254,.343,.448])
    label(loc,.746,title,14,True)
    ax.plot([0,100],[0,100],color='#8da3af',ls='--',lw=1.2)
    ax.fill_between([0,100],[0,0],[0,100],color='#f0f8f6')
    for mask,clr,mk in [(x*y>0,sea,'o'),(x*y<0,amber,'^'),(x*y==0,note,'s')]:
        ax.scatter(abs(x[mask]),abs(y[mask]),s=61 if mk=='o' else 80,c=clr,edgecolors='white',marker=mk,zorder=4,lw=.85)
    ax.set_xlabel(xlab+' gap (percentage points)',labelpad=8)
    ax.set_ylabel(ylab+' gap (percentage points)',labelpad=7)
    ax.grid(color=grid,lw=.65);ax.set_axisbelow(True)
    ax.set_xlim(-3,103);ax.set_ylim(-3,103)
    ax.set_xticks(range(0,101,25));ax.set_yticks(range(0,101,25));ax.tick_params(length=0,pad=4)
    preserved=x*y>0
    smaller=(abs(x)>abs(y)+1e-10)&preserved
    ax.text(.06,.91,f'{sum(smaller)} of {sum(preserved)} same-order pairs',transform=ax.transAxes,weight='bold',color=sea)
    ax.text(.06,.84,'had smaller gaps.',transform=ax.transAxes,color=sea)
for x,c,m,t in [(.105,sea,'o','Same order'),(.32,amber,'^','Reversed order'),(.552,note,'s','Tie in one sample')]:
    fig.add_artist(Line2D([x],[.118],marker=m,ms=8,color=c,transform=fig.transFigure))
    label(x+.017,.118,t,11,True)
label(.062,.051,'Gaps are absolute differences in effort-adjusted upper capture percentages. Pairs share species. Only Amanã contrasts seasons.',10,False,note)
fig.savefig(root/'time.svg',metadata={'Date':None})
if __name__=='__main__' and '--preview' in sys.argv:
    fig.savefig(root.parent.parent/'v28_preview.png',dpi=100)
