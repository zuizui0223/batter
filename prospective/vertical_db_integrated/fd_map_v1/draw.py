"""python3 draw.py : two stacked maps (upper and lower layer) and the forest check."""
import os,numpy as np,pandas as pd,shapefile,matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt; from matplotlib.collections import PolyCollection; from matplotlib.colors import LinearSegmentedColormap,Normalize; from matplotlib import font_manager as fm
from matplotlib.path import Path; from matplotlib.patches import PathPatch
H=os.path.dirname(os.path.abspath(__file__)); 
for w in('Regular','Bold'): fm.fontManager.addfont(f'/usr/share/fonts/opentype/noto/NotoSansCJK-{w}.ttc')
plt.rcParams['font.family']='Noto Sans CJK JP'; INK,SUB,GRID='#191919','#666666','#d9d9d6'
C=pd.read_csv(H+'/results/map.csv'); V=pd.read_csv(H+'/results/check_map_rule.csv')
cm=LinearSegmentedColormap.from_list('b',['#eaf2fc','#b9d5f7','#7fb2ef','#418de3','#1a62b8','#0b3a75']); nrm=Normalize(.20,.44)
X0,X1,Y0,Y1=-93,-33.5,-35,18
def proj(x,y,z): x=np.asarray(x,float);y=np.asarray(y,float); return (x-X0)+.30*(y-Y0),.60*(y-Y0)+z
fig=plt.figure(figsize=(9,13.2),dpi=150,facecolor='white'); ax=fig.add_axes([.02,.335,.96,.555]); ax.set_aspect('equal'); ax.axis('off')
sh=shapefile.Reader(shp=open(H+'/inputs/ne_110m_countries.shp','rb'))
def layer(col,z,lab,sub):
    fx,fy=proj([X0,X1,X1,X0],[Y0,Y0,Y1,Y1],z); fr=PathPatch(Path(np.c_[np.r_[fx,fx[0]],np.r_[fy,fy[0]]]),fc='#f7f7f5',ec='#bdbdb8',lw=1.1,zorder=z+1); ax.add_patch(fr)
    for s in sh.shapes():
        p=np.r_[s.parts,len(s.points)]
        for a,b in zip(p[:-1],p[1:]):
            q=np.array(s.points[a:b]); 
            if q[:,0].max()<X0 or q[:,0].min()>X1 or q[:,1].max()<Y0 or q[:,1].min()>Y1: continue
            x,y=proj(q[:,0],q[:,1],z); pt=PathPatch(Path(np.c_[x,y]),fc='#e6e6e1',ec='#e6e6e1',lw=.4,zorder=z+2); pt.set_clip_path(fr.get_path(),ax.transData); ax.add_patch(pt)
    P=[]
    for r in C.itertuples(): P.append(np.c_[proj([r.lon0,r.lon1,r.lon1,r.lon0],[r.lat0,r.lat0,r.lat1,r.lat1],z)])
    ax.add_collection(PolyCollection(P,array=C[col].values,cmap=cm,norm=nrm,edgecolors='face',linewidths=.25,zorder=z+3))
    x,y=proj(X0+2.4,Y0+1.5,z); ax.text(x+.6,y+2.6,lab,fontsize=22,fontweight='bold',color=INK,zorder=z+5,va='bottom'); ax.text(x+.6,y+.6,sub,fontsize=14,color=SUB,zorder=z+5,va='bottom')
Z=37; layer('fd_lower',0,'下層',f'平均 {C.fd_lower.mean():.2f}')
for x,y in((X0,Y0),(X1,Y0),(X1,Y1)): a=proj(x,y,0); b=proj(x,y,Z); ax.plot([a[0],b[0]],[a[1],b[1]],color='#bdbdb8',lw=1.1,ls=(0,(4,3)),zorder=.5 if y==Y1 else 1.5)
layer('fd_upper',Z,'上層',f'平均 {C.fd_upper.mean():.2f}'); ax.set_xlim(-1,X1-X0+.30*(Y1-Y0)+1); ax.set_ylim(-1,Z+.6*(Y1-Y0)+1)
fig.text(.045,.965,'ヘラコウモリ科では、下層のほうが機能が多様と推定',fontsize=24,fontweight='bold',color=INK); fig.text(.045,.937,'70種の体の大きさ・翼・食性の違いを、上層と下層で別々に集計。ほかの科は含まない',fontsize=14.5,color=SUB)
fig.text(.045,.915,f'中南米の森林{len(C):,}格子（灰色は対象外）',fontsize=14.5,color=SUB)
cx=fig.add_axes([.30,.318,.40,.013]); cb=fig.colorbar(plt.cm.ScalarMappable(nrm,cm),cax=cx,orientation='horizontal'); cb.outline.set_visible(False); cb.set_ticks([.2,.26,.32,.38,.44]); cb.ax.tick_params(labelsize=12.5,colors=SUB,length=0,pad=5); fig.text(.285,.318,'低い',fontsize=13.5,color=SUB,ha='right'); fig.text(.715,.318,'高い',fontsize=13.5,color=SUB)
b=fig.add_axes([.13,.074,.44,.172]); L=.2; b.axhline(0,color='#a9a9a4',lw=1); b.axvline(0,color='#a9a9a4',lw=1); same=V.observed*V.from_other_forests>0
b.scatter(V.from_other_forests[same],V.observed[same],s=75,color='#257de0',ec='white',lw=1.2,zorder=3); b.scatter(V.from_other_forests[~same],V.observed[~same],s=70,fc='white',ec='#8a8a85',lw=2,zorder=3)
b.set_xlim(-.13,.23); b.set_ylim(-.15,.21); b.set_xticks([-.1,0,.1,.2]); b.set_yticks([-.1,0,.1,.2]); b.tick_params(labelsize=12.5,colors=SUB,length=0); [s.set_visible(False) for s in b.spines.values()]; b.set_xlabel('ほかの森の位置から推定した差',fontsize=13,color=SUB); b.set_ylabel('実際の差（下層−上層）',fontsize=13,color=SUB)
fig.text(.045,.262,f'実際の森での確認：{len(V)}森林中{int(same.sum())}で、上下どちらが多様かが一致',fontsize=17,fontweight='bold',color=INK)
fig.text(.62,.205,'● 向きが一致',fontsize=14,color='#257de0'); fig.text(.62,.180,'○ 向きが不一致',fontsize=14,color=SUB); fig.text(.62,.135,'各点は1つの森。その森の\n高さの記録を使わずに推定。\n0より上は下層が多様。',fontsize=13,color=SUB,linespacing=1.55,va='center')
fig.text(.045,.012,'高さ：batter DB v9の捕獲（25森林）。種の名簿：立体SDM地図と同じ分布図。地図は推定で、各格子の実測ではない。',fontsize=11,color=SUB)
fig.savefig(H+'/results/functional_diversity_map.png',facecolor='white')
