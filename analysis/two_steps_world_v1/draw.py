"""python3 draw.py : results/figure.png"""
import os,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; os.chdir(os.path.dirname(os.path.abspath(__file__))); plt.rcParams['font.family']='Noto Sans CJK JP'; ink,sub='#191919','#666666'
C={'fruit':('#257de0','果実'),'nectar':('#f47230','蜜'),'animal_glean':('#00a583','葉や地面の獲物'),'flutter':('#e09a00','虫（一定の高さの声）'),'aerial':('#9a9a9a','空中の虫')}; J=dict(Emballonuridae='サシオ',Hipposideridae='カグラ',Megadermatidae='アラコウモリ',Miniopteridae='ユビナガ',Molossidae='オヒキ',Mormoopidae='クチビル',Nycteridae='ミゾ',Phyllostomidae='ヘラ（中南米）',Pteropodidae='オオコウモリ（旧世界）',Rhinolophidae='キクガシラ',Vespertilionidae='ヒナ',Natalidae='アシナガ')
W=pd.read_csv('results/wing_groups.csv',index_col=0); V=pd.read_csv('results/voice_groups.csv',index_col=0)
fig=plt.figure(figsize=(9,15),facecolor='white'); fig.text(.05,.984,'大陸が違っても、科が違っても、\n同じ食べ方なら似た体になる',fontsize=23,weight='bold',color=ink,va='top',linespacing=1.35); fig.text(.05,.912,'世界のコウモリ。1つの丸＝1つの科の中で同じ食べ方をする種の平均（大きいほど種が多い）。\n線は、同じ食べ方の科どうしを結ぶ。',fontsize=12.5,color=sub,va='top',linespacing=1.5)
x=.05
for k,(c,l) in C.items(): q=fig.text(x+.022,.861,l,fontsize=11.8,color=ink,va='center'); fig.patches.append(matplotlib.patches.Circle((x+.009,.861),.0065,transform=fig.transFigure,color=c)) if False else fig.text(x,.861,'●',fontsize=14,color=c,va='center',family='DejaVu Sans'); fig.canvas.draw(); x=q.get_window_extent().transformed(fig.transFigure.inverted()).x1+.022
def panel(pos,M,a,b,xl,yl,title,off,lim):
    ax=fig.add_axes(pos); fig.text(.05,pos[1]+pos[3]+.021,title,fontsize=14,weight='bold',color=ink,va='center')
    for k,(c,_) in C.items():
        q=M[[i.endswith('|'+k) for i in M.index]]; m=q[[a,b]].mean()
        for i,r in q.iterrows(): ax.plot([m[a],r[a]],[m[b],r[b]],color=c,lw=2,alpha=.55,zorder=1)
        ax.scatter(q[a],q[b],s=60+26*np.sqrt(q.n)*3,color=c,edgecolor='white',lw=1.3,zorder=3,alpha=.95)
        for i,r in q.iterrows(): o=off.get(i,(0,-20,'center')); dx,dy,ha=o or (0,0,'center'); o is None or ax.annotate(J[i.split('|')[0]],(r[a],r[b]),(dx,dy),textcoords='offset points',ha=ha,va='center',fontsize=11,color=ink,zorder=5)
    ax.set_xlim(*lim[0]); ax.set_ylim(*lim[1]); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(xl,fontsize=12,color=sub); ax.set_ylabel(yl,fontsize=12,color=sub); [v.set_color('#d8d8d8') for v in ax.spines.values()]
panel([.09,.515,.87,.305],W,'aspect','loading','幅の広い翼　←　　縦横比　　→　細長い翼','大きい翼　←　翼面荷重　→　小さい翼','翼の形（430種）',{'Phyllostomidae|animal_glean':(-17,0,'right'),'Phyllostomidae|fruit':(-17,9,'right'),'Phyllostomidae|nectar':(0,18,'center'),'Pteropodidae|fruit':(-17,-12,'right'),'Pteropodidae|nectar':(14,4,'left'),'Vespertilionidae|aerial':(26,-11,'left'),'Vespertilionidae|animal_glean':(0,-20,'center'),'Hipposideridae|flutter':(20,0,'left'),'Rhinolophidae|flutter':(-20,0,'right'),'Megadermatidae|animal_glean':(-12,10,'right'),'Molossidae|aerial':(-22,0,'right')},((-1.75,2.15),(-1.3,1.55)))
panel([.09,.165,.87,.295],V,'pitch','length','低い声　←　　声の高さ　　→　高い声','短い声　←　声の長さ　→　長い声','声（464種）　※黄色は声で決めた群れ',{'Phyllostomidae|animal_glean':None,'Phyllostomidae|fruit':(20,-16,'left'),'Phyllostomidae|nectar':(18,0,'left'),'Megadermatidae|animal_glean':(12,-4,'left'),'Nycteridae|animal_glean':(-12,0,'right'),'Vespertilionidae|aerial':(-30,10,'right'),'Vespertilionidae|animal_glean':(-16,-6,'right'),'Mormoopidae|aerial':(14,2,'left'),'Miniopteridae|aerial':(14,2,'left'),'Molossidae|aerial':(20,0,'left'),'Natalidae|aerial':(0,16,'center'),'Rhinolophidae|flutter':(-22,0,'right'),'Hipposideridae|flutter':(-22,0,'right')},((-1.75,1.85),(-1.6,2.6)))
fig.text(.05,.128,'同じ食べ方の中では：手の比が大きい種が上にいる割合（42調査、129種）',fontsize=13,weight='bold',color=ink,va='center'); R=[('中南米\n網',67),('中南米\n録音',66),('北米\n録音',65),('旧世界\n網',61),('欧州\n録音',57),('全体',64)]
b=fig.add_axes([.09,.052,.87,.058]); b.axhline(50,color=sub,lw=1,ls=(0,(4,3))); 
for i,(l,v) in enumerate(R): b.bar(i,v-50,bottom=50,width=.5,color='#257de0' if l!='全体' else '#191919'); b.text(i,v+1.2,'%d%%'%v,ha='center',va='bottom',fontsize=12.5,weight='bold',color=ink); b.text(i,48.3,l,ha='center',va='top',fontsize=10.5,color=ink,linespacing=1.15)
b.set_ylim(49.5,70); b.set_xlim(-.95,5.6); b.axis('off'); b.text(-.95,50.4,'偶然50%',ha='left',va='bottom',fontsize=9.5,color=sub)
fig.savefig('results/figure.png',dpi=120)
