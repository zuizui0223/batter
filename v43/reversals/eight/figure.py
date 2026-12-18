"""Observed upper-share shifts and Bayesian credible intervals on both species."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D

base=Path(__file__).resolve().parent
fonts=Path(os.environ.get("CJK_DIR","/usr/share/fonts/opentype/noto"))
def jp(size,bold=False):
    return FontProperties(fname=fonts/("NotoSansCJK-"+("Bold" if bold else "Regular")+".ttc"),size=size)
ink="#152f46"
muted="#455f72"
line="#d9e3e9"
teal="#007a6b"
rust="#a24724"
blue="#375b90"
fig=plt.figure(figsize=(13.5,9.8),facecolor="white")
def text(x,y,s,size=10,c=ink,bold=False,ha="left"):
    fig.text(x,y,s,fontproperties=jp(size,bold),color=c,ha=ha,va="center")
def rule(y):
    fig.add_artist(Line2D([.033,.968],[y,y],transform=fig.transFigure,color=line,lw=1))
text(.033,.954,"鉛直順位が逆転した８件で、どちらの種の上層割合が変わったか",19,ink,True)
text(.034,.903,"評価森林の上層捕獲割合から、ほかの森林の平均を引いた値。点は観測差、横線は計数誤差を考慮した95％信用区間。",11,muted)
text(.035,.863,"●  翼指比が大きい種",10,teal,True)
text(.216,.863,"◆  翼指比が小さい種",10,blue,True)
text(.415,.863,"太字の差は、変化幅が相手を上回る確率が95％以上。",10,muted)
rule(.833)
y0=.172
y1=.777
d=(y1-y0)/8
a=fig.add_axes([.403,y0,.342,y1-y0])
a.spines[:].set_visible(False)
a.tick_params(axis="both",colors=muted,length=0,pad=6,labelsize=9.3)
a.set(ylim=(8,0),xlim=(-100,100),xticks=[-100,-50,0,50,100],yticks=[])
a.grid(axis="x",color=line,lw=.75)
a.axvline(0,c="#7590a4",lw=1.2)
for x,s in [(.034,"評価森林"),(.194,"種"),(.574,"上層割合の差（ポイント）"),(.793,"差"),(.876,"逆転確率"),(.939,"一次林*")]:
    text(x,.805,s,10,ink,True,"left" if x<.3 else "center")
z=pd.read_csv(base/"results/eight.csv")
for i,r in z.iterrows():
    y=y1-(i+.5)*d
    rule(y1-i*d)
    text(.034,y,f"{i+1:02d}",9,muted,True)
    text(.067,y,r.target.replace("Amana","Amanã").replace("_SEMA3",""),10.2,ink,True)
    for col,mk,c,j in [("high","o",teal,-.201),("low","D",blue,.201)]:
        xx=i+.5+j
        name=r[col].replace("_"," ").capitalize()
        fig.text(.194,y-j*d,name,fontsize=10.4,style="italic",color=c,va="center")
        a.plot([r[col+"_lo"],r[col+"_hi"]],[xx,xx],color=c,alpha=.7,lw=2.3,solid_capstyle="round")
        a.scatter(r[col+"_change"],xx,marker=mk,s=49,color=c,edgecolor="white",linewidth=.7,zorder=3)
        fig.text(.793,y-j*d,f"{r[col+'_change']:+.1f}",fontsize=10.7,weight="bold" if r.more_change==r[col] else "normal",
                 color=c,va="center",ha="center")
    for x,num in [(.876,r.joint),(.939,r.primary_joint)]:
        lab="—" if x>.9 and i==1 else f"{100*num:.1f}%"
        fig.text(x,y,lab,ha="center",va="center",fontsize=10.4,color=ink if num>=.95 else rust)
rule(y0)
text(.035,.105,"*  Paracou の捕獲を一次林に限定し、両種が５捕獲以上の調査で再計算。02 は Paracou を使わない。Guaribas は SEMA3。",10,muted)
text(.035,.063,"同じ記録を共有する種対がある。森林間の差には網の位置・調査時間・捕獲されやすさも影響し、個体の移動量は示さない。",10,muted)
fig.savefig(base/"eight.png",dpi=160,facecolor="white")
