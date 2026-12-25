import sys,struct,pathlib,numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
H=pathlib.Path(__file__).resolve().parent
OUT=H/'dedup' if '--dedup' in sys.argv else H
d=pd.read_csv(OUT/'map7.csv.gz')
lines=[]
with open(H.parents[1]/'fd_map_v1/inputs/ne_110m_countries.shp','rb') as f:
 f.seek(100)
 while header:=f.read(8):
  b=f.read(2*struct.unpack('>ii',header)[1])
  if struct.unpack_from('<i',b)[0]!=5:continue
  l,s,r,n,m,k=struct.unpack_from('<4d2i',b,4)
  if l>-32 or r<-94 or s>20 or n<-35:continue
  parts=np.frombuffer(b,'<i4',m,44)
  xy=np.frombuffer(b,'<f8',2*k,44+4*m).reshape(-1,2)
  lines.extend(np.split(xy,parts[1:]))
fig=plt.figure(figsize=(16,10),facecolor='#f9faf7')
ink='#163647'
def label(x,y,s,size=12,**kw):fig.text(x,y,s,fontsize=size,color=ink,**kw)
label(.034,.935,'Functional diversity across seven height bands',25,weight='bold')
label(.035,.893,'Reference projection   /   Neotropical forest cells   /   DB v1.2 capture traits and survey histories',14)
for j in range(7):label(.226+j*.115,.838,f'{5*j}–{5*j+5} m',13,ha='center',weight='bold')
for i,(key,name) in enumerate(zip(['flight','sound','diet','fruit'],['Flight morphology','Echolocation','Diet composition','Tree-fruit use'])):
 h=d[d.axis==key]; y=.655-i*.185
 label(.035,y+.108,name,14,weight='bold')
 label(.035,y+.077,f'{len(h):,} cells',11)
 a,b,c,e=h.lon0,h.lon1,h.lat0,h.lat1
 pts=np.stack([a,c,b,c,b,e,a,e],axis=1).reshape(-1,4,2)
 values=h.filter(regex='^layer').values
 norm=Normalize(values.min(),values.max())
 for j in range(7):
  ax=fig.add_axes([.17+j*.115,y,.112,.173])
  ax.add_collection(PolyCollection(lines,facecolors='#e3e8e6',edgecolors='#a3b2b2',linewidth=.32))
  layer=PolyCollection(pts,array=values[:,j],cmap='viridis',norm=norm,edgecolors='face',linewidth=.25)
  ax.add_collection(layer);ax.set(xlim=(-92,-33),ylim=(-34,18),aspect='equal');ax.axis('off')
 cb=fig.colorbar(layer,cax=fig.add_axes([.036,y+.045,.098,.012]),orientation='horizontal',ticks=[norm.vmin,norm.vmax],format='%.2f')
 cb.outline.set_visible(False);cb.ax.tick_params(length=0,labelsize=10)
label(.035,.055,'Rao’s Q   •   Each row has its own scale. At least five matched species per cell. Grey indicates no estimate.',12)
label(.035,.026,'Local vegetation held at reference conditions. The seven bands are modelled. Field validation covers upper versus lower use only.',11)
fig.savefig(OUT/'map7.png',dpi=155)
from PIL import Image
with Image.open(OUT/'map7.png') as im:
 im.convert('RGB').quantize(256,dither=Image.Dither.NONE).save(OUT/'map7.png',optimize=True)
