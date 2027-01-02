from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from matplotlib.patches import Ellipse,Polygon
import fitz
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from io import BytesIO
navy='#173442';teal='#087c71';rust='#c35f32';grey='#65777a'
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'text.color':navy,'axes.labelcolor':navy})
def pdf(f):
 s=BytesIO();f.savefig(s,format='pdf');plt.close(f)
 return fitz.open(stream=s.getvalue(),filetype='pdf')
def fig1():
 f,axs=plt.subplots(1,4,figsize=(10,3.45))
 f.subplots_adjust(left=.008,right=.992,bottom=.06,top=.85,wspace=.07)
 for j,a in enumerate(axs):
  a.set(xlim=(0,1),ylim=(0,1));a.axis('off')
  a.set_title(['A   Membership','B   Order','C   Separation','D   Diversity'][j],weight='bold',loc='left',size=11)
  a.axhspan(.45,1,color='#e4f1ee');a.axhspan(.07,.45,color='#f5ece0')
  for x,y,w in [(.12,.75,.39),(.81,.83,.52),(.49,.93,.40),(.97,.40,.21),(.24,.30,.2)]:
   a.plot([x,x],[.07,y],c='#acbaa9',lw=3,zorder=1)
   a.add_patch(Ellipse((x,y),w,.18,color='#b5cdbd',zorder=2,clip_on=True))
  a.axhline(.45,ls='--',color=grey,lw=.7)
  for k,(x,y,c,m) in enumerate([(.33,.70,teal,'o'),(.57,.22,rust,'^'),(.72,.56,navy,'s')]):
   if j in (1,2) and k==2:continue
   a.scatter(x,y,c=c,marker=m,s=95,edgecolor='white',zorder=4)
  if j==1:a.text(.42,.68,'higher',weight='bold');a.text(.14,.20,'lower',weight='bold')
  if j==2:
   a.annotate('',(.78,.70),(.78,.22),arrowprops=dict(arrowstyle='<->',color=navy))
   a.text(.09,.52,'70% vs 20%',weight='bold')
  if j==3:
   a.text(.04,.84,'Upper Q',weight='bold');a.text(.04,.32,'Lower Q',weight='bold')
  a.text(.5,0,['Local species list','Which is higher?','50-point gap','Upper Q − lower Q'][j],ha='center',weight='bold',size=9)
 return pdf(f)
def fig2():
 f,a=plt.subplots(figsize=(10,2.32));f.subplots_adjust(left=.01,right=.99,bottom=.04,top=.96)
 a.axis('off');a.set(xlim=(0,100),ylim=(-.55,3.55))
 for i,(name,n,note) in enumerate([('Trait distances',28,'93 species   /   37 surveys'),('Within-guild order',19,'63 species   /   589 pair records'),('Lidar mechanism',20,'15,588 footprints'),('Community projection',15,'17 matched surveys')]):
  a.barh(3-i,n,height=.57,left=28,color=[teal,navy,'#829895',rust][i])
  a.text(0,3-i,name,va='center',size=11,weight='bold')
  a.text(29,3-i,str(n)+' groups',color='white',weight='bold',va='center')
  a.text(59,3-i,note,va='center',size=11)
 return pdf(f)
def fig3():
 d=pd.read_csv('../pool/scales.csv').query("null=='fixed' and subset=='all'")
 f,axs=plt.subplots(1,2,figsize=(10,2.85));f.subplots_adjust(left=.18,right=.96,top=.82,bottom=.21,wspace=.30)
 for j,a in enumerate(axs):
  a.set_title(['A   Rank agreement (%)','B   Separation covariance'][j],weight='bold',loc='left',size=11)
  v=d[d.metric==['rank','separation'][j]].set_index('trait')
  a.axvline(50 if not j else 0,c=grey,lw=.8,ls=':')
  for i,k in enumerate(['wing','long','low']):
   r=v.loc[k];s=1 if j else 100
   a.plot([s*r.q025,s*r.q975],[i,i],color='#9faeac',lw=4)
   a.scatter(s*r.observed,i,s=70,c=[teal,rust,navy][i],zorder=4)
  a.set_ylim(2.5,-.5);a.set_yticks([0,1,2],['Digit ratio','Call duration','Low frequency'] if not j else ['']*3)
 return pdf(f)
def fig5():
 d=pd.read_csv('../sdm/layers.csv').query("model=='integrated'")
 f,axs=plt.subplots(2,2,figsize=(10,4.6),sharex=True,sharey=True)
 f.subplots_adjust(left=.13,right=.97,bottom=.19,top=.88,hspace=.13,wspace=.11)
 for i,k in enumerate(['motor','sensory']):
  for j,p in enumerate(['known','sdm']):
   a=axs[i,j];x=d[(d.fd==k)&(d.pool==p)]
   y=x.contrast;z=x.observed_contrast;ok=y*z>0
   assert len(x)==17 and sum(ok)==[[17,8],[15,9]][i][j]
   a.axhline(0,lw=.65,c=grey);a.axvline(0,lw=.65,c=grey)
   a.plot([-1,1],[-1,1],ls=':',lw=.8,c=grey)
   a.scatter(z,y,c=np.where(ok,teal,rust),s=37,edgecolors='white',lw=.45)
   a.text(.035,.83,str(sum(ok))+' / 17',weight='bold',transform=a.transAxes,size=11)
   if not j:a.set_ylabel(['Wing','Sonar'][i]+' · predicted')
   if not i:a.set_title(['Observed local list','Climate-weighted candidates'][j],weight='bold',size=11)
 f.text(.54,.055,'Observed difference in Rao Q',ha='center',size=11)
 return pdf(f)
figs=[fig1(),fig2(),fig3(),fitz.open('../distance/DistanceFD.pdf'),fig5()]
for k,v in zip(['body','head','bold'],['liberation/LiberationSerif-Regular.ttf','dejavu/DejaVuSans.ttf','dejavu/DejaVuSans-Bold.ttf']):
 pm.registerFont(TTFont(k,'/usr/share/fonts/truetype/'+v))
W,H=595,842;doc=fitz.open()
for page,source in enumerate(Path('Manuscript.md').read_text().split('\n---\n'),1):
 buf=BytesIO();c=Canvas(buf,pagesize=(W,H));y=H-77;images=[]
 def line(x,y,text,font,size,color):
  c.setFillColor(color);c.setFont(font,size);c.drawString(x,y,text)
 line(48,H-37,'FOREST BAT ASSEMBLAGES    /    RESEARCH ARTICLE', 'bold',8,teal)
 line(461,H-37,'WORKING DRAFT','bold',8,grey)
 c.setStrokeColor('#bdd2cf');c.line(48,H-47,W-48,H-47)
 line(48,25,'Vertical niches and functional diversity     /     January 2027','head',8,grey)
 line(510,25,f'{page:02}   /   07','bold',8,teal)
 for para in source.strip().split('\n\n'):
  if para.startswith('@figure'):
   k=int(para[-1]);a=figs[k-1][0].rect;h=(W-96)*a.height/a.width
   y-=h-4;images.append((k,fitz.Rect(48,H-y-h,W-48,H-y)));y-=15;continue
  font,size,lead,col='body',12.5,17.1,navy
  if para.startswith('# '):font,size,lead,col='bold',20,24,navy;para=para[2:]
  elif para.startswith('## '):font,size,lead,col='bold',11,15,teal;para=para[3:]
  elif para.startswith('Figure '):font,size,lead,col='head',9.2,12.4,grey
  elif para.startswith(('Denzinger A','Roemer C','Castillo-Figueroa D')):font,size,lead,col='body',10,12,grey
  chunk=''
  for word in para.split():
   if pm.stringWidth((chunk+' '+word).strip(),font,size)>W-96:
    line(48,y,chunk,font,size,col);y-=lead;chunk=''
   chunk=(chunk+' '+word).strip()
  line(48,y,chunk,font,size,col);y-=lead+8
 print(page,round(y));assert y>29
 c.save();doc.insert_pdf(fitz.open(stream=buf.getvalue(),filetype='pdf'))
 for k,rect in images:doc[-1].show_pdf_page(rect,figs[k-1],0)
doc.save('VerticalNiches.pdf',garbage=4,deflate=True)
