"""Digitize the published insect count cells, retaining source total mismatches."""
import re,sys
from pathlib import Path
import pdfplumber,pandas as pd,numpy as np
f=Path(sys.argv[1]);o=Path(sys.argv[2])
rows=[]
with pdfplumber.open(f) as p:
 for j in range(14,28):
  # printed appendices, PDF 15–28. Table coordinates calibrated on original PDF.
  order='Coleoptera' if j<=21 else 'Hemiptera' if j<=24 else 'Neuroptera_s_l' if j==25 else 'Hymenoptera'
  centers=([166.8,193.2,216.2,239.2,262.2,285.2,308.2,331.2,354.2,377.2,400.2] if j<=21 else
  [160,186.8,210.6,234.8,259.3,282.8,305.3,328.3,351.3,374.3,397.3] if j<=24 else
  [148.7,174.2,199.2,224.2,249.2,274.2,299.2,324.2,349.2,374.2,399.2] if j==25 else
  [159.5,183.1,206.7,230.7,254.7,278.7,302.7,326.7,350.7,374.7,398.7])
  w=p.pages[j].extract_words();v=[x for x in w if re.fullmatch(r'\d+/\d+',x['text'])]
  for a in v:
   cx=(a['x0']+a['x1'])/2
   if abs(cx-centers[0])>8:continue
   y=a['top'];line=[x for x in w if abs(x['top']-y)<2.5]
   name=' '.join(x['text'] for x in line if x['x1']<centers[0]-9).replace('*','').strip()
   if not re.match(r'^[A-Z][a-z]+ [a-z]',name):continue
   total_traps,total=map(int,a['text'].split('/'))
   cells=[0]*10;freq=[0]*10
   for b in line:
    if not re.fullmatch(r'\d+/\d+',b['text']):continue
    c=(b['x0']+b['x1'])/2;idx=int(np.argmin(np.abs(np.array(centers)-c)))
    if idx==0:continue
    assert abs(c-centers[idx])<10,(j,name,c,idx)
    assert cells[idx-1]==0,(j,name,idx)
    freq[idx-1],cells[idx-1]=map(int,b['text'].split('/'))
   # Names may have printed subgeneric qualifiers. Store original; order-specific aggregation uses all rows with consistent counts.
   good=sum(cells)==total and sum(freq)==total_traps
   rows.append(dict(order=order,taxon=name,page=j+1,total_reported=total,trap_count_reported=total_traps,count_sum=sum(cells),trap_count_sum=sum(freq),consistent=good,**{f'position_{k+1}_count':v for k,v in enumerate(cells)},**{f'position_{k+1}_traps':v for k,v in enumerate(freq)}))
d=pd.DataFrame(rows);print(d.groupby('order').agg(rows=('taxon','size'),consistent=('consistent','sum'),reported=('total_reported','sum'),parsed=('count_sum','sum')))
print(d[~d.consistent][['order','taxon','page','total_reported','count_sum','trap_count_reported','trap_count_sum']].to_string(index=False))
d.to_csv(o,index=False)
