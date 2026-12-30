import pandas as pd,numpy as np
d=pd.read_csv('effects.csv').query("model=='main'").set_index(['panel','trait','niche'])
T=['peak','duration','digit','aspect','loading','mass']
Y=['temp','rain','fruit','invert','open','short','sparse','upper']
s=['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="940" viewBox="0 0 1060 940"><rect width="1060" height="940" fill="#f8fafb"/><g font-family="Arial, sans-serif">']
def label(x,y,t,size=15,weight=400,c='#183447',a='start'):
 s.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{c}" text-anchor="{a}">{t}</text>')
label(34,42,'Bat traits across ecological niche axes',29,700)
label(35,73,'Partial rank correlations   /   Region and phylogeny adjusted   /   Body mass adjusted for other traits',17)
for i,(k,title) in enumerate([('six','Range and diet  ·  94 species'),('capture','Capture subset  ·  34 species in 19 forests'),('acoustic','Acoustic subset  ·  25 species in 9 forests')]):
 y=112+i*258;label(35,y,title,20,700)
 for j,name in enumerate(['Warmer','Wetter','Fruit','Invert.','Less cover','Shorter','Less LAI','Upper use']):label(240+j*101,y+28,name,14,600,a='middle')
 for l,(x,t) in enumerate(zip(T,['Peak frequency','Call duration','Digit III / V','Aspect ratio','Wing loading','Body mass'])):
  b=y+36+l*30;label(35,b+20,t)
  for j,n in enumerate(Y):
   h=240+j*101
   if (k,x,n) not in d.index or not np.isfinite(d.loc[(k,x,n),'r']):label(h,b+20,'—',15,a='middle');continue
   r,q=d.loc[(k,x,n),['r','q']]
   u=min(1,abs(r)/.8);c=[9,105,108] if r>0 else [169,67,24];fill='#'+''.join('%02x'%round(245*(1-u)+v*u) for v in c)
   s.append(f'<rect x="{h-49}" y="{b}" width="98" height="28" rx="3" fill="{fill}"/>')
   label(h,b+20,('0.00' if abs(r)<.005 else f'{r:+.2f}')+('*' if q<.05 else ''),15,600,'white' if u>.64 else '#152e3d','middle')
label(35,889,'Teal = positive    /    Orange = negative    /    * BH q below 0.05 within panel    /    — missing or invariant',15)
label(35,916,'Upper use is relative to the local assemblage. Range-level vegetation does not measure space at each flight location.',14)
open('matrix.svg','w').write('\n'.join(s+['</g></svg>']))
