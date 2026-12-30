import pandas as pd
s=pd.read_csv('summary.csv')
lines=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1070 1000" width="1070" height="1000"><rect width="1070" height="1000" fill="#f7f9fa"/><g font-family="Arial, sans-serif">']
def label(x,y,v,size=16,weight=400,anchor='start',color='#213548'):
 lines.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{color}">{v}</text>')
label(35,46,'Bat traits and niche variation across 20 phylogenies',30,700)
label(35,78,'Teal  •  BM rate correlation, median and range across trees       Orange  ○  Spearman correlation across species',16)
for v in [-1,-.5,0,.5,1]:
 x=575+255*v;label(x,116,f'{v:g}',15,600,'middle')
 lines.append(f'<path d="M{x} 125 V915" stroke="#a5b8c2" stroke-width="{1.5 if not v else .55}"/>')
label(921,116,'BM median',14,600,'middle')
y=151
for name,panel,series in [('Global climate and vegetation    /    98 species','global',[('voice_low','rain','Low calls × rainfall'),('voice_low','trees','Low calls × tree cover'),('voice_low','height','Low calls × vegetation height'),('finger','trees','Digit III/V × tree cover')]),('Plant diet    /    60 species','fruit_extended',[('finger','food_height','Digit III/V × plant stature')]),('Within-forest upper use    /    33 species, captures','capture',[('finger','capture','Digit III/V'),('aspect','capture','Aspect ratio'),('loading','capture','Wing loading'),('voice_low','capture','Low calls'),('voice_long','capture','Long calls'),('mass','capture','Body mass')]),('Above-canopy use    /    24 species','canopy',[('voice_low','above','Low calls'),('voice_long','above','Long calls'),('finger','above','Digit III/V')])]:
 lines.append(f'<rect x="28" y="{y-22}" width="1010" height="32" rx="4" fill="#dde8ed"/>')
 label(40,y,name,17,700);y+=41
 for a,b,title in series:
  r=s.query('panel==@panel and trait==@a and niche==@b').iloc[0]
  label(41,y,title);label(921,y,f'{r.BM:+.2f}',17,600,'middle')
  lines.append(f'<path d="M{575+255*r.BM_min} {y-5} H{575+255*r.BM_max}" stroke="#008478" stroke-width="3"/><circle cx="{575+255*r.BM}" cy="{y-5}" r="6" fill="#008478"/><circle cx="{575+255*r.spearman}" cy="{y-5}" r="8" stroke="#cb651d" fill="none" stroke-width="2.5"/>')
  y+=42
label(35,949,'Tree ranges are not confidence intervals. Low calls = negative log peak frequency. Relative height indices differ by method.',15)
label(35,974,'BM is a conditional model. Independent species variation can change inferred associations. Cohorts overlap.',15)
open('comparison.svg','w').write('\n'.join(lines+['</g></svg>']))
