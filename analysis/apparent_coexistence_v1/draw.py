"""python3 draw.py : results/figure.png"""
import os,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.patches import Ellipse; os.chdir(os.path.dirname(os.path.abspath(__file__))); plt.rcParams['font.family']='Noto Sans CJK JP'; ink,sub,blue,org,gr='#191919','#666666','#257de0','#f47230','#c4c4c4'
D=pd.read_csv('results/rows.csv'); F=pd.read_csv('results/forests.csv',index_col=0); h=D[D.forest=='Paracou'].reset_index(drop=True); foc='carollia_perspicillata'; i=h.index[h.key==foc][0]; same=(h.post-h.post[i]).abs()<1/3; same[i]=False; room=same&(h.food==h.food[i]); n0,n1,n2=len(h)-1,int(same.sum()),int(room.sum()); print(n0,n1,n2,h[room].key.tolist())
fig=plt.figure(figsize=(9,12.6),facecolor='white'); fig.text(.05,.98,'地図では45種と同居。\n暮らし方まで同じなのは%d種だけ'%n2,fontsize=24,weight='bold',color=ink,va='top',linespacing=1.35); fig.text(.05,.888,'仏領ギアナの森 Paracou の46種。オレンジが Carollia perspicillata、青がその同居相手。',fontsize=12.6,color=sub,va='top')
rng=np.random.default_rng(8); N=len(h); col=lambda m:[org if k==i else blue if m[k] else gr for k in range(N)]; z=lambda m:[5 if k==i else 4 if m[k] else 3 for k in range(N)]
def dots(ax,x,y,m):
    c=col(m)
    for k in np.argsort(z(m)): ax.scatter(x[k],y[k],s=150 if k==i else 62,color=c[k],edgecolor='white',lw=1,zorder=z(m)[k])
T=[('平面（地図）','同じ森にいる',n0),('＋ 高さ','同じくらいの高さ',n1),('＋ 餌','高さも餌も同じ',n2)]; X=[.05,.365,.68]; ax=[]
for a,(t1,t2,n) in zip(X,T): fig.text(a+.135,.847,t1,fontsize=14.5,weight='bold',color=ink,ha='center',va='top'); fig.text(a+.135,.818,t2,fontsize=11.5,color=sub,ha='center',va='top'); fig.text(a+.135,.79,'%d種'%n,fontsize=25,weight='bold',color=blue,ha='center',va='top'); ax.append(fig.add_axes([a,.365,.27,.37]))
r=np.sqrt(rng.uniform(.02,.9,N)); th=rng.uniform(0,2*np.pi,N); ax[0].add_patch(Ellipse((0,0),2.1,1.9,color='#f1f1f1',zorder=0)); dots(ax[0],r*np.cos(th)*.98,r*np.sin(th)*.9,np.ones(N,bool)); ax[0].set_xlim(-1.1,1.1); ax[0].set_ylim(-1.1,1.1)
y=100*h.post.values; 
for b in ax[1:]:
    for lo,hi,c in((0,100/3,'#f1f1f1'),(100/3,200/3,'#f8f8f8'),(200/3,100,'#f1f1f1')): b.axhspan(lo,hi,color=c,zorder=0)
    b.set_ylim(-1,101)
dots(ax[1],rng.uniform(-.8,.8,N),y,same.values); ax[1].set_xlim(-1,1); order=['animal_glean','fruit','nectar','aerial','omnivore','blood']; x=h.food.map({k:j for j,k in enumerate(order)}).values+rng.uniform(-.28,.28,N); dots(ax[2],x,y,room.values); ax[2].set_xlim(-.55,5.55)
for j,l in enumerate(['葉の\n獲物','果実','蜜','空の\n虫','雑食','血']): ax[2].text(j,-3.5,l,ha='center',va='top',fontsize=10,color=sub,linespacing=1.15)
for b,l in((100/6,'下'),(50,'中'),(500/6,'上')): ax[1].text(-1.1,b,l,fontsize=12.5,color=sub,ha='center',va='center')
for b in ax: b.set_xticks([]); b.set_yticks([]); [v.set_visible(False) for v in b.spines.values()]
fig.text(.05,.272,'31の森の平均：1種あたりの同居相手',fontsize=14,weight='bold',color=ink,va='top'); c=fig.add_axes([.24,.075,.70,.165]); v=[F.flat.mean(),F.height.mean(),F['height x food type'].mean()]; 
for k,(a,l) in enumerate(zip(v,('平面','＋ 高さ','＋ 餌'))): c.barh(2-k,a,height=.56,color=gr if k==0 else blue,zorder=3); c.text(-.25,2-k,l,ha='right',va='center',fontsize=13.5,color=ink); c.text(a+.2,2-k,'%.1f種'%a+('' if k==0 else '（%d%%）'%round(100*a/v[0])),va='center',fontsize=14,weight='bold',color=ink)
c.set_xlim(0,17); c.set_ylim(-.5,2.5); c.axis('off'); c.axvline(0,color=sub,lw=1)
fig.text(.05,.02,'高さ：上の網で捕れた割合。上の図は差が3分の1未満を「同じくらい」とした。下の図は、高さの重なり具合を\n重みにして数えた。',fontsize=10.6,color=sub,linespacing=1.5); fig.savefig('results/figure.png',dpi=120)
