import fit as F
import pandas as pd,numpy as np
F.fit('joint')
F.fit('peak_control',extra=['voice_low'])
F.fit('guild_center')
F.c['foraging_group']=F.c.foraging_group.fillna('unknown')
F.fit('all72',within=False)
for g in ['aerial','animal_glean','fruit','nectar','omnivore']:
 saved=F.c
 F.c=F.c[F.c.foraging_group!=g]
 F.fit('without_'+g)
 F.c=saved
r=pd.DataFrame(F.out,columns='model omit species_out tree metric term forests species rows shots df beta lo hi p p_shuffle'.split())
r.to_csv('checks.csv',index=False)
print(r.query("term=='short*ratio' and metric=='run'").round(4).to_string(index=False))
