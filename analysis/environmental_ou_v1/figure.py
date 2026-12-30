import pandas as pd,numpy as np
s=pd.read_csv('summary.csv');s=s[s.scenario=='BM']
items=[('capture','finger','env','Digit III/V · upper capture share'),('acoustic','finger','env','Digit III/V · upper acoustic share'),('fruit','finger','env','Digit III/V · food plant stature')]
for panel in ['sound','sound_measured','sound_core']:
 for t,a in [('voice_low','Peak frequency'),('voice_long','Call duration')]:
  for k in ['climate','vegetation']:
   items.append((panel,t,k,a+' · '+k))
svg=['<svg width="1080" height="916" viewBox="0 0 1080 916" xmlns="http://www.w3.org/2000/svg"><rect width="1080" height="916" fill="#f7f9fc"/><g font-family="Arial,sans-serif">']
def label(x,y,t,z=16,w=400,anc='start'):
 svg.append(f'<text x="{x}" y="{y}" font-size="{z}" font-weight="{w}" text-anchor="{anc}" fill="#193349">{t}</text>')
def pos(x):return 533+15*x
label(36,47,'Does a changing optimum improve the OU model?',29,700)
label(36,80,'AICc gain over a constant optimum    /    Points show medians and lines span the 20 trees',17)
for i in range(-10,26,5):
 x=pos(i);label(x,122,str(i),14,600,'middle')
 svg.append(f'<path d="M{x} 132 V820" stroke="#93a8bb" stroke-width="{2 if i==0 else 0.6}"/>')
label(972,122,'Gain',15,700,'middle')
y=156
for j,(p,t,e,name) in enumerate(items):
 if j in [0,3,7,11]:
  title={0:'Wing digits    /    separate cohorts',3:'Calls    /    all 369 species',7:'Calls    /    measured-source subset, 257 species',11:'Calls    /    complete six-trait subset, 98 species'}[j]
  svg.append(f'<rect x="27" y="{y-22}" width="1025" height="32" fill="#e1e9f2" rx="4"/>');label(40,y,title,17,700);y+=38
 r=s.query('panel==@p and trait==@t and env==@e').iloc[0]
 label(42,y,name+(f' ({int(r.n)})' if j<3 else ''))
 color='#007568' if r.gain>0 else '#ad4914'
 svg.append(f'<path d="M{pos(r.min_gain)} {y-5} H{pos(r.max_gain)}" stroke="{color}" stroke-width="3"/><circle cx="{pos(r.gain)}" cy="{y-5}" r="6" fill="{color}"/>')
 label(972,y,f'{r.gain:+.2f}',16,600,'middle');y+=35
label(36,861,'Positive values favor the environmental optimum. Ranges are tree sensitivity, not confidence intervals.',15)
label(36,887,'Compare climate and vegetation within each cohort. Values are not effect sizes and do not identify selection.',15)
open('comparison.svg','w').write('\n'.join(svg+['</g></svg>']))
