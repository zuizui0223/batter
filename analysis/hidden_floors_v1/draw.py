"""python3 draw.py : results/figure.png"""
import os,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; os.chdir(os.path.dirname(os.path.abspath(__file__))); plt.rcParams['font.family']='Noto Sans CJK JP'
S=pd.read_csv('results/species.csv',index_col=0); S=S[S.forests>=6]; ink,sub,blue,org='#191919','#666666','#257de0','#f47230'
col={'animal_glean':0,'omnivore':1,'blood':1,'fruit':2.95,'nectar':4.75,'aerial':4.75}; S['x']=S.food.map(col); hi={'carollia_perspicillata','artibeus_lituratus','phyllostomus_elongatus','phyllostomus_hastatus'}
fig,ax=plt.subplots(figsize=(9,13),facecolor='white'); fig.subplots_adjust(left=.085,right=.97,top=.80,bottom=.085)
fig.text(.05,.975,'地図では同じ森にいる。\n横から見ると、別の階に住んでいる',fontsize=23,weight='bold',color=ink,va='top',linespacing=1.35)
fig.text(.05,.89,'中南米の6つ以上の森で捕れた23種。1つの点＝1種の平均の高さ。\n縦の列は、食べ物が同じ仲間。',fontsize=13.5,color=sub,va='top',linespacing=1.5)
for a,b,c,l in((0,100/3,'#f1f1f1','下の階'),(100/3,200/3,'#f8f8f8','両方'),(200/3,100,'#f1f1f1','上の階')): ax.axhspan(a,b,color=c,zorder=0); ax.text(-.42,(a+b)/2,l,rotation=90,fontsize=13,color=sub,ha='center',va='center')
side={k:(1 if i%2 else -1) for i,k in enumerate(S[S.food=='fruit'].sort_values('up').index)}; side.update(carollia_perspicillata=-1,artibeus_lituratus=-1,carollia_brevicauda=1,mesophylla_macconnelli=1,artibeus_obscurus=-1,dermanura_cinerea=1,platyrrhinus_helleri=-1,uroderma_bilobatum=1,artibeus_planirostris=1,sturnira_lilium=-1,sturnira_tildae=-1,rhinophylla_pumilio=1)
dy={'platyrrhinus_helleri':-.6,'uroderma_bilobatum':-1.6,'artibeus_planirostris':.3,'mesophylla_macconnelli':2.2,'artibeus_lituratus':.8,'artibeus_obscurus':.9,'dermanura_cinerea':.3,'sturnira_lilium':-1,'glossophaga_soricina':-1.3,'myotis_nigricans':1.3}
def link(a,b,t,dx,tx,ha):
    x=S.x[a]; ax.annotate('',(x+dx,100*S.up[b]),(x+dx,100*S.up[a]),arrowprops=dict(arrowstyle='<->',color=org,lw=2.2,shrinkA=3,shrinkB=3),zorder=2); ax.text(x+dx+tx,50*(S.up[a]+S.up[b]),t,fontsize=12.5,color=ink,weight='bold',ha=ha,va='center',linespacing=1.4,zorder=6,bbox=dict(fc='#f8f8f8',ec='none',pad=1.5))
for k,r in S.iterrows():
    y=100*r.up; h=k in hi; fr=r.food=='fruit'; s=side.get(k,1) if fr else (-1 if r.x>4 else 1); ax.scatter(r.x,y,s=120 if h else 78,color=org if h else blue,edgecolor='white',lw=1.2,zorder=4); g,e=k.split('_'); ax.text(r.x+.075*s,y+dy.get(k,0),f'{g.capitalize()} {e}',fontsize=10.6,color=ink,weight='bold' if h else 'normal',style='italic',ha='left' if s>0 else 'right',va='center',zorder=5)
link('phyllostomus_elongatus','phyllostomus_hastatus','同じ属でも、\n8つの森すべてで\n同じ種が上',0,.09,'left')
ax.plot([2.95,2.95],[100*S.up['carollia_perspicillata'],100*S.up['artibeus_lituratus']],color=org,lw=2.2,alpha=.55,zorder=1)
ax.text(3.05,12.5,'どちらも果実食。\n19の森すべてで\nA. lituratus が上',fontsize=12.5,weight='bold',color=ink,va='center',ha='left',linespacing=1.4)
for x,l in((0,'葉や地面の\n獲物'),(1,'雑食・血'),(2.95,'果実'),(4.75,'蜜・\n空中の虫')): ax.text(x,101.5,l,fontsize=12.5,color=ink,ha='center',va='bottom',linespacing=1.25)
ax.set_xlim(-.3,5.05); ax.set_ylim(-2,100); ax.set_xticks([]); ax.set_yticks([]); ax.tick_params(length=0,labelsize=11.5,colors=sub,pad=18); [v.set_visible(False) for v in ax.spines.values()]
fig.text(.05,.03,'高さ：上の網で捕れた割合（網の数で補正）。Trachops、Lophostoma、Gardnerycteris、Tonatia は\n獲物を葉や地面から取る仲間。Desmodus は血を吸う。',fontsize=11,color=sub,linespacing=1.5); fig.savefig('results/figure.png',dpi=120)
