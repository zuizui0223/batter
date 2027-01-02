"""python3 draw.py : results/figure.png"""
import os,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; os.chdir(os.path.dirname(os.path.abspath(__file__))); plt.rcParams['font.family']='Noto Sans CJK JP'; ink,sub,blue,org='#191919','#666666','#257de0','#f47230'
R=[('同じ属','（近い親戚）\n104組',2.21,.33),('同じ科の別の属','2,457組',1.66,.47),('別の科','（遠い親戚）\n1,999組',1.73,.85)]
fig=plt.figure(figsize=(9,10.6),facecolor='white'); T=lambda y,q,z,c=ink,w='normal',x=.05,**k: fig.text(x,y,q,fontsize=z,color=c,weight=w,va='top',**k)
T(.98,'近い親戚は横に分かれ、\n遠い親戚ほど縦にも分かれる',27,w='bold',linespacing=1.3); T(.868,'南北アメリカの森のコウモリ96種、4,560組。\n横＝地図の上で離れる　縦＝森の中で違う高さを使う',13,sub,linespacing=1.5)
T(.79,'種どうしの離れ方のうち、「縦」が占める割合',15,w='bold'); a=fig.add_axes([.05,.45,.9,.30])
for i,(l,m,h,v) in enumerate(R):
    s=v/(h+v)*100; a.bar(i,s,width=.52,color=org); a.text(i,s+1,'%.0f%%'%s,ha='center',fontsize=23,weight='bold',color=ink)
a.axhline(0,color=sub,lw=1); a.set_ylim(0,41); a.set_xlim(-.5,2.5); a.axis('off')
for i,(l,m,h,v) in enumerate(R): x=.05+.9*(i+.5)/3; fig.text(x,.437,l,ha='center',va='top',fontsize=14.5,color=ink,weight='bold'); fig.text(x,.412,m,ha='center',va='top',fontsize=11.5,color=sub,linespacing=1.35)
T(.335,'同じ尺度で測った離れ方（出会う確率が半分になる回数）',15,w='bold'); b=fig.add_axes([.27,.075,.62,.215])
for i,(l,m,h,v) in enumerate(R): y=-i; b.barh(y+.19,h,height=.33,color=blue); b.barh(y-.19,v,height=.33,color=org); b.text(h+.04,y+.19,'横 %.1f回'%h,va='center',fontsize=12.5,color=ink); b.text(v+.04,y-.19,'縦 %.1f回'%v,va='center',fontsize=12.5,color=ink); b.text(-.06,y,l,ha='right',va='center',fontsize=13,color=ink)
b.axvline(0,color=sub,lw=1); b.set_xlim(0,2.75); b.axis('off'); T(.05,'高さは上下の網の捕獲、分布は世界の分布図から。「半分」1回で、同じ種どうしに比べて出会う確率が半分。',10.5,sub)
fig.savefig('results/figure.png',dpi=120)
