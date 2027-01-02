"""python3 draw.py : results/figure.png"""
import os,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.colors import LinearSegmentedColormap as LS,Normalize; os.chdir(os.path.dirname(os.path.abspath(__file__))); plt.rcParams['font.family']='Noto Sans CJK JP'; PAL=['#2a78d6','#1baf7a','#eda100','#4a3aa7']; ink,sub,blue,org='#191919','#666666','#257de0','#f47230'
c=pd.read_csv('results/cells.csv.gz'); B=LS.from_list('b',['#d6e6fa','#257de0','#0b2f66']); O=LS.from_list('o',['#fde6d8','#f47230','#7a2c08']); R0=126
def grid(v,ok): g=np.full((R0,360),np.nan); q=c[ok&(c.row<R0)]; g[q.row,q.col]=q[v]; return g
land=pd.Series(True,c.index); fo=(c.forest==1)&(c.S>=5); c['one']=1.
fig=plt.figure(figsize=(9,14),facecolor='white'); fig.text(.05,.982,'熱帯の森の暮らし方は、どの大陸も約4通り',fontsize=23,weight='bold',color=ink,va='top'); fig.text(.05,.950,'種数は3倍違っても、暮らし方の数はほとんど変わらない。1,123種の分布図に、手・声・餌・系統から\n推定した高さを重ねた。',fontsize=12.5,color=sub,va='top',linespacing=1.5)
a=fig.add_axes([.02,.545,.96,.355]); X,Y=np.meshgrid(np.arange(361),np.arange(R0+1)); sh,sq,gap=.42,.46,62
for lev,(v,l) in enumerate((('S','平面の種数（ふつうの地図）'),('lower','下の階の種数'),('upper','上の階の種数'))):
    x=X+sh*(R0-Y); y=-Y*sq+lev*gap; n=Normalize(0,125 if v=='S' else 60); a.pcolormesh(x,y,grid('one',land),cmap=LS.from_list('g',['#ececec','#ececec']),zorder=lev*3,rasterized=True); a.pcolormesh(x,y,grid(v,fo),cmap=B,norm=n,zorder=lev*3+1,rasterized=True); cx=[0,360,360,0,0]; cy=[0,0,R0,R0,0]; a.plot([i+sh*(R0-j) for i,j in zip(cx,cy)],[-j*sq+lev*gap for j in cy],color='#bdbdbd',lw=.9,zorder=lev*3+2); a.text(4+sh*6,-(R0-6)*sq+lev*gap+1,l,fontsize=12.5,weight='bold',color=ink,va='bottom',zorder=20)
a.set_xlim(-2,418); a.set_ylim(-R0*sq-3,2*gap+4); a.axis('off')
def bar(x,y,w,cm_,t0,t1,lab): b=fig.add_axes([x,y,w,.009]); b.imshow(np.linspace(0,1,200)[None],aspect='auto',cmap=cm_); b.set_xticks([]); b.set_yticks([]); [s.set_visible(False) for s in b.spines.values()]; fig.text(x-.008,y+.0045,t0,ha='right',va='center',fontsize=10.5,color=sub); fig.text(x+w+.008,y+.0045,t1,ha='left',va='center',fontsize=10.5,color=sub); fig.text(x+w/2,y-.006,lab,ha='center',va='top',fontsize=10.5,color=sub)
bar(.56,.531,.27,B,'0','125種（階60）','')
fig.text(.05,.508,'暮らし方の数（使う高さと餌の取り方が似た種は、1つに数える）',fontsize=14,weight='bold',color=ink,va='top'); d=fig.add_axes([.02,.245,.96,.24]); d.pcolormesh(X,-Y,grid('one',land),cmap=LS.from_list('g',['#ececec','#ececec']),rasterized=True); d.pcolormesh(X,-Y,grid('rooms',fo),cmap=O,norm=Normalize(1,5.5),rasterized=True); d.set_xlim(0,360); d.set_ylim(-R0,-4); d.axis('off'); bar(.07,.27,.16,O,'1','5.5通り','')
S_=pd.read_csv('results/tropics.csv.gz'); J=dict(South_America='中南米',East_Asia='アジア',Australasia='ニューギニア・豪州',Africa='アフリカ'); W=S_.groupby('region')[['S','rooms']].median(); K=S_.groupby('region')[['fruit','nectar','blood','omnivore','animal_glean','flutter','aerial']].mean(); P=[('果実・蜜',['fruit','nectar'],PAL[0]),('血・雑食',['blood','omnivore'],PAL[1]),('葉や地面の獲物',['animal_glean'],PAL[2]),('虫（一定の高さの声で探す）',['flutter'],PAL[3]),('空中の虫',['aerial'],'#cfcfcf')]
e=fig.add_axes([.25,.066,.70,.115])
for i,(r,l) in enumerate(J.items()):
    y=3-i; x=0
    for n,k,col in P: w=100*K.loc[r,k].sum(); e.barh(y,w-.5,left=x,height=.62,color=col); x+=w
    e.text(-1.5,y+.13,l,ha='right',va='center',fontsize=12,color=ink); e.text(-1.5,y-.3,'%d種 → %.1f通り'%(W.S[r],W.rooms[r]),ha='right',va='center',fontsize=10.5,weight='bold',color=ink)
e.set_xlim(0,100); e.set_ylim(-.55,3.5); e.axis('off'); fig.text(.05,.232,'暮らし方の数は似ていて、中身が違う',fontsize=14,weight='bold',color=ink,va='top')
x=.05
for n,k,col in P: fig.patches.append(plt.Rectangle((x,.1955),.016,.0095,transform=fig.transFigure,color=col)); q=fig.text(x+.021,.2,n,fontsize=10.8,color=ink,va='center'); fig.canvas.draw(); x=q.get_window_extent().transformed(fig.transFigure.inverted()).x1+.018
fig.text(.25,.058,'餌の取り方ごとの種の割合。熱帯の森の格子（96 km四方、10種以上）の中央値と平均。',fontsize=10.5,color=sub,va='top')
fig.text(.05,.012,'色つきは森の格子だけ（木の密度で判定）。旧世界は高さの実測が少なく、階の分け方は仮の値。',fontsize=11,color=sub); fig.savefig('results/figure.png',dpi=130)
