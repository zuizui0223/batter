"""python3 draw.py : results/figure.png"""
import pandas as pd,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.collections import PolyCollection; from matplotlib.colors import LinearSegmentedColormap as LC; plt.rcParams['font.family']='Noto Sans CJK JP'
o=pd.read_csv('results/map.csv.gz',index_col=0); T=pd.read_csv('results/tests.csv').iloc[:2].set_index('trait'); g=pd.read_csv('../fd_by_function_v1/results/map.csv.gz',index_col=0)
cell=96486.27222222; ry=96514.95774648; x0,y0=-17367529.,7348382.; a_,e_=6378137.,.0818191908426215; k0=np.cos(np.radians(30))/np.sqrt(1-e_**2*np.sin(np.radians(30))**2); la=np.radians(np.linspace(-89,89,180001)); sn=np.sin(la); Yy=a_*(1-e_**2)*(sn/(1-e_**2*sn**2)-np.log((1-e_*sn)/(1+e_*sn))/(2*e_))*1/(2*k0); lt=lambda r:np.degrees(np.interp(y0-r*ry,Yy,la)); w=np.degrees(cell/(a_*k0))/2*1.04
X0,X1,Y0,Y1=-101,-33,-36,24; SH,SQ=.34,.5
def J(x,y,z): return x+SH*(y-Y0),SQ*(y-Y0)+z
def P(d,z): 
    t,b=lt(d.row.values)+.03,lt(d.row.values+1)-.03; return [[J(*q,z) for q in((x-w,l),(x+w,l),(x+w,h),(x-w,h))] for x,l,h in zip(d.lon.values,b,t)]
L=g[(g.lon>X0)&(g.lon<X1)&(g.lat>Y0)&(g.lat<Y1)]; ink,sub='#191919','#666666'
fig=plt.figure(figsize=(9,13.4),facecolor='white'); fig.text(.05,.98,'立体の機能的多様性マップ',fontsize=24,weight='bold',color=ink,va='top'); fig.text(.05,.943,'同じ場所を、林冠側と地面側に分けた。色が濃いほど、その層の種どうしの違いが大きい。\n中南米のヘラコウモリ科',fontsize=13.5,color=sub,va='top',linespacing=1.55)
for nm,ttl,cols,y in(('voice','感じる道具（声）','#e6eefa #9cc4f2 #257de0 #0b3573',.463),('finger','動く道具（翼の指の比）','#fdebdf #f9b88f #f47230 #7c2f06',.03)):
    ax=fig.add_axes([.03,y+.03,.94,.375]); d=o.dropna(subset=[nm+'_upper']); v=np.r_[d[nm+'_upper'],d[nm+'_lower']]; lo,hi=np.quantile(v,[.03,.97]); cm=LC.from_list('q',cols.split()); H=35
    for zx,lay in((0,'lower'),(H,'upper')):
        ax.add_patch(plt.Polygon([J(X0,Y0,zx),J(X1,Y0,zx),J(X1,Y1,zx),J(X0,Y1,zx)],facecolor='#f6f7f8',edgecolor='#cfd3d8',lw=1)); ax.add_collection(PolyCollection(P(L,zx),facecolor='#dcdcdc',edgecolor='none')); pc=PolyCollection(P(d,zx),array=d[nm+'_'+lay].values,cmap=cm,clim=(lo,hi),edgecolor='none'); ax.add_collection(pc)
        if lay=='lower':
            for q in((X0,Y0),(X1,Y0),(X1,Y1)): a,b=J(*q,0),J(*q,H); ax.plot([a[0],b[0]],[a[1],b[1]],color='#b8bec5',lw=1.1,ls=(0,(4,3)),zorder=0)
        xx,yy=J(X1,Y0,zx); ax.text(X0-1,zx+4.6,('林冠側' if lay=='upper' else '地面側'),fontsize=15,weight='bold',color=ink,ha='right'); ax.text(X0-1,zx+.6,f"平均 {T.loc[nm,lay]:.2f}",fontsize=13,color=sub,ha='right')
    ax.set_xlim(X0-15,X1+SH*(Y1-Y0)+1); ax.set_ylim(-1,H+SQ*(Y1-Y0)+1); ax.set_aspect('equal'); ax.axis('off'); fig.text(.05,y+.418,ttl,fontsize=17.5,weight='bold',color=ink,va='center'); fig.text(.95,y+.418,f"{int(T.loc[nm,'species'])}種・{int(T.loc[nm,'cells']):,}格子",fontsize=13,color=sub,va='center',ha='right')
    ca=fig.add_axes([.42,y+.018,.3,.0095]); cb=fig.colorbar(pc,cax=ca,orientation='horizontal'); cb.outline.set_visible(False); cb.set_ticks([]); fig.text(.41,y+.0225,f'小さい {lo:.1f}',fontsize=12,color=sub,ha='right',va='center'); fig.text(.73,y+.0225,f'大きい {hi:.1f}',fontsize=12,color=sub,va='center')
fig.text(.05,.014,'種ごとの平均の高さと分布図からの推定。灰色は森林でない所か、値が足りない所。',fontsize=11.5,color=sub); fig.savefig('results/figure.png',dpi=120)
