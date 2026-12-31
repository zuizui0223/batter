"""python3 draw.py : results/figure.png"""
import pandas as pd,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams['font.family']='Noto Sans CJK JP'
A=pd.read_csv('results/added.csv').set_index('axis'); M=pd.read_csv('results/how_far.csv').set_index('axis'); ink,sub='#191919','#666666'; BL,OR,GR='#257de0','#f47230','#1f9d6b'
for a in('beetles','moths'): A.loc[a,['n','relatives','both']]=[M.species[a],max(M.relatives_genus[a],0),max(M.both_genus[a],0)]
Rw=[('気候',[('rain','雨の量',BL),('season','季節の差',BL),('cold_winter','冬の寒さ',BL),('few_trees','木の少なさ',BL)]),('高さ',[('in_forest','森の中の高さ',OR),('food_height','食べる植物の高さ',OR),('above_canopy','林冠の上',BL)]),('餌の種類',[('plant_share','植物食の割合','#888888'),('flies','ハエ・カの割合',GR),('beetles','甲虫の割合','#888888'),('moths','ガの割合','#888888')])]
fig=plt.figure(figsize=(9,11.6),facecolor='white'); fig.text(.05,.977,'機能的形質から、\nニッチはどこまでわかるか',fontsize=23,weight='bold',color=ink,va='top',linespacing=1.3); fig.text(.05,.878,'初めて見る属の種で、ニッチの違いを何%当てられるか',fontsize=14,color=sub,va='top')
ax=fig.add_axes([.31,.105,.65,.66]); y=0; tick=[]
for g,L in Rw:
    ax.text(-40,y-.05,g,fontsize=15.5,weight='bold',color=ink,va='center'); y+=.85
    for a,l,c in L:
        r,b=max(A.relatives[a],0)*100,max(A.both[a],0)*100; ax.barh(y,100,height=.62,color='#f4f4f4',lw=0,zorder=0); ax.barh(y,r,height=.62,color='#b9bec5',lw=0); ad=b-r
        if ad>=.5: ax.barh(y,ad-.4,left=r+.4,height=.62,color=c,lw=0)
        ax.text(b+1.6,y,f'{b:.0f}%'+(f'（形質で＋{ad:.0f}）' if ad>=.5 else ''),va='center',fontsize=13.5,color=ink); ax.text(-1.5,y,l,ha='right',va='center',fontsize=14,color=ink); y+=.86
    y+=.35
ax.set_ylim(y-.5,-.6); ax.set_xlim(0,100); ax.axis('off')
for x,yy,c,l in((.05,.832,'#b9bec5','近縁種を知っていればわかる分。色は、形質が足す分'),(.05,.804,BL,'主に声'),(.30,.804,OR,'主に指の比'),(.57,.804,GR,'主に体の大きさ・翼面荷重')): fig.patches.append(plt.Rectangle((x,yy-.007),.024,.014,transform=fig.transFigure,facecolor=c,edgecolor='none')); fig.text(x+.032,yy,l,fontsize=12.5,color=ink,va='center')
fig.text(.05,.05,'形質が足す分は6形質すべての合計（食べる植物の高さは指の比だけ）。色は、一番\nよく当てる形質。種の数は25〜125。0%は、平均を答えるのと変わらないという意味。',fontsize=11.5,color=sub,va='center',linespacing=1.6); fig.savefig('results/figure.png',dpi=125)
