import pandas as pd,shutil
d=pd.read_csv('../eco_sonar_v1/species.csv',index_col=0).copy()
d['dry_quartile']=pd.qcut(d.rain,4,labels=False)
d['dry']=-d.rain_total
d['eco']=-d.rain_eco
d['local']=-d.rain_local
d['open']=-d.trees
d['bio']=-d.rain_bio
d['humidity']=-d.RH_eco
d['withinRH']=-d.RH_local
d['biomeRH']=-d.RH_bio
d['dryRH']=-d.RH_total
d['insect']=(d.diet_invertebrate_pct>=90)&d.diet_primary
d[['family','realm','mass','voice_low','voice_long','aspect','loading','finger','dry','eco','local','open','bio','humidity','withinRH','biomeRH','dryRH','freq','benefit','dry_quartile','insect','direct','logsize','desert','height','lai','rain','plant_share','diet_primary']].to_csv('world.csv')
shutil.copyfile('../environmental_ou_v1/trees.npz','world.npz')
