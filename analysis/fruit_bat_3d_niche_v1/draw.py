"""python3 draw.py : results/figure.png"""
from data import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib import font_manager as fm; from matplotlib.collections import PolyCollection; from matplotlib.colors import LinearSegmentedColormap
plt.rcParams['font.family']=[f.name for f in fm.fontManager.ttflist if 'Sans CJK JP' in f.name][:1] or ['Noto Sans CJK JP']; plt.rcParams['axes.unicode_minus']=False
ink,sub='#191919','#666666'; BLUE,OR='#257de0','#f47230'; ex=lambda x:1/(1+np.exp(-x)); n_=np.load('results/suitability.npz'); SU=pd.DataFrame(n_['suit'],index=n_['id'],columns=n_['key']); cs=pd.read_csv('results/species.csv').set_index('key'); hz=pd.read_csv('results/horizontal_auc.csv').set_index('key').auc
# observed heights: species effect in the captures (shrunken)
d=H.reset_index(drop=True); fi=pd.factorize(d.landscape_id)[0]; si,sk=pd.factorize(d.key); y=d.y.to_numpy(float); v=d.v.to_numpy(float); q=M.fit(y,v,fi,si)[0]; Vv=q[0]*(fi[:,None]==fi)+q[1]*(si[:,None]==si)+np.diag(q[2]+v); W=np.linalg.inv(Vv); mu=(W@y).sum()/W.sum(); Zz=(si[:,None]==np.arange(len(sk))).astype(float); u=q[1]*Zz.T@(W@(y-mu)); ob=pd.DataFrame(dict(h=ex(mu+u),n=Zz.sum(0)),index=np.array(sk,dtype=object)); ob['food']=fd.food[ob.index]; ob['temp']=cs.temp.reindex(ob.index); ob.round(3).to_csv('results/observed_height.csv')
print(ob.round(2).sort_values('food').to_string())
A,B='carollia_perspicillata','artibeus_lituratus'; ov=(Z[:,list(sp).index(A)]&Z[:,list(sp).index(B)]).sum()/(Z[:,list(sp).index(A)]|Z[:,list(sp).index(B)]).sum(); print('shared cells',round(ov,2),'suitability correlation',round(np.corrcoef(SU[A],SU[B])[0,1],2),'AUC',hz[A].round(2),hz[B].round(2),'upper',cs.upper[A],cs.upper[B])
fig=plt.figure(figsize=(9,13.6),facecolor='white'); cmap=LinearSegmentedColormap.from_list('b',['#eef4fc','#a9cdf5','#257de0','#0d3f80'])
fig.text(.05,.975,'同じ気候に住む2種が、森の中では別の高さを使う',fontsize=21,weight='bold',color=ink,va='top'); fig.text(.05,.943,'地図は予測：水平＝気候の適合度、上下＝食べる果実（高木か低木か）',fontsize=13.5,color=sub,va='top')
def slab(ax,val,z,vm):
    sx=lambda lo,la:lo+.42*la; sy=lambda lo,la:.52*la+z; x=c.lon.values; yy=c.lat.values; h=c.h.values
    P=[[(sx(a-w_,b-e),sy(0,b-e)),(sx(a+w_,b-e),sy(0,b-e)),(sx(a+w_,b+e),sy(0,b+e)),(sx(a-w_,b+e),sy(0,b+e))] for a,b,e in zip(x,yy,h)]; ax.add_collection(PolyCollection(P,array=val,cmap=cmap,edgecolors='face',linewidths=.3,clim=(0,vm))); return sx,sy
vm=.65
def near(k):
    r=c[Z[:,list(sp).index(k)]]; km=np.array([np.min(np.hypot((r.lon.values-a)*np.cos(np.radians(b)),r.lat.values-b)) for a,b in zip(c.lon,c.lat)])*111.2; return np.where(km<=500,SU[k].reindex(c.index).values,0)
for j,(k,nm,wh) in enumerate(((A,'セバタンビヘラコウモリ','低木の実が多い'),(B,'オオアメリカフルーツコウモリ','高木の実が多い'))):
    ax=fig.add_axes([.04+.475*j,.475,.455,.40]); s=near(k); up=cs.upper[k]; slab(ax,s*(1-up),0,vm); slab(ax,s*up,54,vm); ax.set_xlim(-128,-18); ax.set_ylim(-31,74); ax.set_aspect('auto'); ax.axis('off')
    sci=k.split('_'); ax.set_title(f'$\\it{{{sci[0].capitalize()}}}$ $\\it{{{sci[1]}}}$\n{wh}（木の実 {fd.tree_fruit_share[k]:.0%}）',fontsize=14,color=ink,pad=2)
    ax.text(-126,38,f'上の層\n{up:.0%}',fontsize=17,weight='bold',color=ink,va='center'); ax.text(-126,-16,f'下の層\n{1-up:.0%}',fontsize=17,weight='bold',color=ink,va='center')
ca=fig.add_axes([.33,.462,.34,.011]); cb=fig.colorbar(plt.cm.ScalarMappable(cmap=cmap,norm=plt.Normalize(0,vm)),cax=ca,orientation='horizontal'); cb.outline.set_visible(False); ca.tick_params(labelsize=11,colors=sub,length=0); fig.text(.5,.432,'気候の適合度 × 層の割合',ha='center',fontsize=12,color=sub)
Q=pd.read_csv('results/after_food_or_climate.csv').set_index('predictor'); xs=np.linspace(.08,1,50); L_=open('results/log.txt').read()
ok=d.key.isin(ob.index[ob.temp.notna()]).to_numpy(); d,y,v=d[ok].reset_index(drop=True),y[ok],v[ok]; fi=pd.factorize(d.landscape_id)[0]; si=pd.factorize(d.key)[0]; ob=ob.dropna(subset=['temp']); X=np.column_stack([np.ones(len(d)),d.food]); th=M.fit(y,v,fi,si,X)[0]; W=np.linalg.inv(th[0]*(fi[:,None]==fi)+th[1]*(si[:,None]==si)+np.diag(th[2]+v)); be=np.linalg.solve(X.T@W@X,X.T@W@y)
for j,(col,lab,tt) in enumerate((('food','木の実の割合（食べる果実のうち）',f'餌：高さの差の{Q.species_variance_removed["food"]:.0%}を説明'),('temp','分布域の年平均気温（℃）','気候（気温と降水量）：0%'))):
    ax=fig.add_axes([.105+.47*j,.075,.385,.285]); e=ob.dropna(subset=[col]); ax.scatter(e[col],e.h,s=30+13*e.n,color=BLUE,alpha=.85,edgecolor='white',linewidth=1.5,zorder=3)
    if j==0: ax.plot(xs,ex(be[0]+be[1]*xs),color=OR,lw=2.5,zorder=2); ax.set_xticks([.2,.4,.6,.8,1]); ax.set_xticklabels(['20%','40%','60%','80%','100%'])
    ax.set_ylim(.13,.82); ax.set_yticks([.2,.4,.6,.8]); ax.set_yticklabels(['20%','40%','60%','80%']); ax.grid(axis='y',color='#e6e6e6',lw=1); ax.set_axisbelow(True); [ax.spines[z].set_visible(False) for z in('top','right','left')]; ax.spines['bottom'].set_color('#bbbbbb'); ax.tick_params(labelsize=12,colors=sub,length=0); ax.set_xlabel(lab,fontsize=13,color=ink); ax.set_title(tt,fontsize=15,weight='bold',color=ink,loc='left',pad=10)
    if j==0: ax.set_ylabel('上の層で捕まる割合',fontsize=13,color=ink)
    for k,t_ in((A,'C. perspicillata'),(B,'A. lituratus')):
        ax.annotate(t_,(e[col][k],e.h[k]),textcoords='offset points',xytext=(0,-24) if k==A else (0,16),ha='center' if j==0 or k==A else 'center',fontsize=11.5,style='italic',color=ink,zorder=5,bbox=dict(fc='white',ec='none',alpha=.8,pad=1))
fig.text(.05,.012,f'下の図は実測：果実食ヘラコウモリ{len(ob)}種、{d.landscape_id.nunique()}森林の捕獲。点の大きさは調べた森の数。',fontsize=11.5,color=sub)
fig.savefig('results/figure.png',dpi=130)
