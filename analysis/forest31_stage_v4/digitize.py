"""Check integer trial-count reconstruction against published Fig2 and Fig3 bar pixels.
Usage: python digitize.py RAW_DIRECTORY (trawl_fig2.webp and trawl_fig3.webp).
Printed denominators transcribed in inputs/trawling_stage_counts.csv. Do not infer missing 10cm discrimination.
"""
from pathlib import Path
import sys,numpy as np,pandas as pd
from PIL import Image
P=Path(__file__).resolve().parent
x=pd.read_csv(P/'inputs/trawling_stage_counts.csv');raw=Path(sys.argv[1]);runs=[]
for fig in [2,3]:
 im=np.array(Image.open(raw/f'trawl_fig{fig}.webp').convert('RGB').resize((1500,1192)))
 for i,r in x.iterrows():
  if fig==3 and (r.target_height_cm==10 or r.attacks==0):continue
  k=5 if r.individual=='field' else int(r.individual[-1])-1;row=k//2;right=k%2
  base=([320,669,1017] if fig==2 else [308,662,1017])[row];top=([117,466,814] if fig==2 else [114,469,823])[row]
  j=([10,20,35,50] if fig==2 else [20,35,50]).index(r.target_height_cm)
  xx=([210,370,530,690] if fig==2 else [236,450,663])[j]+(720 if right else 0)
  xx+=((36 if fig==2 else 48) if r.surface=='grass' else (-36 if fig==2 else -48) if r.surface=='PVC' else 0)
  a=im[top-3:base+1,xx-2:xx+3,:].astype(float).mean(1)
  if r.surface=='water':ok=(a[:,2]>120)&(a[:,0]<100)&(a[:,1]<100)
  elif r.surface=='grass':ok=(a[:,1]>125)&(a[:,0]<100)&(a[:,2]<100)
  else:ok=(a.max(1)-a.min(1)<15)&(a.mean(1)>55)&(a.mean(1)<150)
  p=np.flatnonzero(ok);longest=max(np.split(p,np.flatnonzero(np.diff(p)>1)+1),key=len)
  frac=(base-(top-3+longest[0]))/(base-top) if len(longest)>3 and (top-3+longest[-1])>base-7 else 0.
  observed=r.attacks if fig==2 else r.correct_target;den=r.trials if fig==2 else r.attacks
  n=int(round(frac*den));assert n==observed and abs(frac*den-n)<.25
  runs.append((r.individual,r.surface,r.target_height_cm,fig,den,n,observed,frac,frac*den-n))
pd.DataFrame(runs,columns=['individual','surface','height_cm','figure','denominator','pixel_count','transcribed_count','pixel_fraction','rounding_residual']).to_csv(P/'outputs/trawl_digitization_audit.csv',index=False)
print('Integer reconstruction agrees for',len(runs),'bars; no guessed data outside plotted cells.')
