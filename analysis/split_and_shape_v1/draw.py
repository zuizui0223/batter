"""python3 draw.py : results/figure.png"""
import os,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; os.chdir(os.path.dirname(os.path.abspath(__file__))); plt.rcParams['font.family']='Noto Sans CJK JP'; ink,sub,blue,org='#191919','#666666','#257de0','#f47230'
D=[('南北アメリカの網','93種',(8,25,32)),('旧世界の網','31種',(7,10,21)),('録音・ヨーロッパ','20種',(18,28,28)),('録音・北米','15種',(7,19,23)),('録音・中南米','19種',(1,7,14))]
S=pd.read_csv('results/hand_splits.csv'); g=S.groupby('third').ok.mean().reindex(['small','middle','large'])*100
fig=plt.figure(figsize=(9,12.6),facecolor='white'); T=lambda y,q,z,c=ink,w='normal',x=.05,**k: fig.text(x,y,q,fontsize=z,color=c,weight=w,va='top',**k)
T(.983,'古く分かれた種ほど、\n縦にも離れている',27,w='bold',linespacing=1.3); T(.888,'縦＝森の中で違う高さを使う。数字は、種どうしの離れ方のうち縦が占める割合（残りは地図の上の離れ）。',11.8,sub)
xs=[.285,.525,.765]; w=.2
for x,l in zip(xs,('1000万年未満','1000万〜3000万年','3000万年以上')): fig.text(x+w/2,.853,l,ha='center',va='center',fontsize=12.5,color=ink,weight='bold')
fig.text(.05,.853,'2種が分かれてから',fontsize=11.5,color=sub,va='center')
for i,(n,k,v) in enumerate(D):
    y=.795-i*.063; fig.text(.05,y+.009,n,fontsize=13,color=ink,va='center'); fig.text(.05,y-.012,k,fontsize=10.5,color=sub,va='center')
    for x,p in zip(xs,v): a=fig.add_axes([x,y-.013,w,.026]); a.barh(0,42,color='#f1f1f1',height=1); a.barh(0,p,color=org,height=1); a.set_xlim(0,42); a.axis('off'); a.text(p+.7,0,'%d%%'%p,va='center',fontsize=13,weight='bold',color=ink)
T(.492,'新しく調べた4つの資料でも、いちばん若い組がいつも最小だった（P=.003）',11.8,sub)
T(.445,'手が大きく変わった分かれ目ほど、\n細長い手の側が上に移っている',20,w='bold',linespacing=1.3); b=fig.add_axes([.07,.105,.86,.255]); b.axhline(50,color=sub,lw=1.2,ls=(0,(4,3))); b.text(1.5,51,'偶然 50%',ha='center',fontsize=10.5,color=sub)
for i,(l,v) in enumerate(zip(('手がほとんど変わらない','中くらい','手が大きく変わった'),g)): b.bar(i,v,width=.5,color=blue,alpha=(.35,.6,1)[i]); b.text(i,v+1.2,'%.0f%%'%v,ha='center',fontsize=19,weight='bold',color=ink); b.text(i,-2.5,l,ha='center',va='top',fontsize=13,color=ink)
b.set_ylim(0,76); b.set_xlim(-.5,2.5); b.axis('off'); T(.066,'系統樹の168の分かれ目を、手の比（第3指÷第5指）の変わり方で3等分。棒は、細長い手になった側が高い割合。\n3つの資料を合わせた向きの相関 +.24（P=.002）。',10.8,sub,linespacing=1.5)
fig.savefig('results/figure.png',dpi=120)
