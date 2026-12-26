"""python3 draw.py : one figure of results/one_scale.csv"""
import pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib import font_manager as fm
have={f.name for f in fm.fontManager.ttflist}; plt.rcParams['font.family']=next((f for f in('Noto Sans CJK JP','IPAexGothic','IPAGothic','Noto Sans JP') if f in have),'sans-serif'); plt.rcParams['axes.unicode_minus']=False
R=pd.read_csv('results/one_scale.csv'); M=R[(R.block=='matrix')&R.held.isna()]
G=[('Phyllostomidae, nets','ヘラコウモリ科\n（網）'),('Phyllostomidae, fruit-eaters, nets','うち果実食\n（網）'),('insect-eaters, nets and sight','虫食い\n（網と目視）'),('insect-eaters, recorders inside forest','虫食い\n（森の中の録音）')]; T_=[('finger','指の骨の比'),('low','声の低さ'),('mass','体重')]
f,ax=plt.subplots(1,3,figsize=(9,4.3),sharey=True); C_='#2a78d6'
for a,(x,t) in zip(ax,T_):
    a.axvline(0,color='#8a8984',lw=1); a.set_title(t,loc='left',fontsize=13,color='#0b0b0b')
    for i,(g,_) in enumerate(G):
        r=M[(M.group==g)&(M.trait==x)].iloc[0]; ok=r.p_tree<.05 and r.k>3; few=r.k<=3
        if not few: a.plot([r.lo,r.hi],[i,i],color=C_,lw=2,solid_capstyle='round')
        a.plot(r.rho,i,'o',ms=10,mfc=C_ if ok else 'white',mec=C_,mew=2); a.annotate(f'{r.rho:.2f}'+(f'（{int(r.k)}地域のみ）' if few else ''),(r.rho,i),xytext=(0,10),textcoords='offset points',ha='center',fontsize=10,color='#0b0b0b')
    a.set_xlim(-.45,1.08); a.set_ylim(3.5,-.6); a.set_xticks([0,.5,1]); a.grid(axis='x',color='#e6e5e0',lw=.8); a.set_axisbelow(True); a.tick_params(length=0,labelsize=10,colors='#52514e'); [s.set_visible(False) for s in a.spines.values()]
ax[0].set_yticks(range(4)); ax[0].set_yticklabels([t for _,t in G],fontsize=11,color='#0b0b0b'); ax[1].set_xlabel('森の高さとの順位相関（右ほど、値が大きい種が上）',fontsize=10,color='#52514e')
f.text(.01,.015,'塗り：系統を入れても P<.05。白抜き：届かない、または地域が3つ以下。線は95%区間。',fontsize=9,color='#52514e'); f.tight_layout(rect=(0,.05,1,1)); f.savefig('results/one_scale.png',dpi=170,facecolor='white')
