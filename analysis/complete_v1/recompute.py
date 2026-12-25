"""python3 recompute.py : every main result again on the completed table, next to the value from the old table."""
import os; H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H+'/../meta_v1'); exec(open('analyse.py').read().split("B=synth(PH,'bone')")[0]); os.chdir(H); rng=np.random.default_rng(2512); N0=4999
OLD=D.copy(); O=[]
def prep(d):
    d=d.copy(); d['taxon_key']=d.taxon_key.astype(str)
    for k,f in d.drop_duplicates('taxon_key').set_index('taxon_key').family.dropna().items():
        if k not in cm.fams.index: cm.fams[k]=f
    d['plant']=100-d.invertebrate_diet; d['fruit']=np.where(d.guild=='fruit',1.,np.where(d.guild.notna()&(d.guild!='unknown'),0.,np.nan)); return d
def sets(d):
    CAP=d[d.method=='capture']; REC=d[(d.method=='acoustic')&(d.invertebrate_diet.fillna(100)>=90)&~d.high_duty&(d.landscape_id!='Greensboro')]; ALL=d[d.landscape_id!='Greensboro'].copy(); ALL['landscape_id']=ALL.landscape_id+' '+ALL.method; ALL['panel_id']=ALL.panel_id.astype(str)+' '+ALL.method; EU=['Aargau','Apennines','Bavarian','Belarus','Limousin','Thayatal']; OW=['Tai','Afi_CrossRiver','Mulanje','Makiling','Palanan','Polillo_Sibulan','Duco_Luzon_Mindanao','Kuala_Lompat','Sepilok']; return dict(EU=d[(d.method=='acoustic')&d.landscape_id.isin(EU)],OW=CAP[CAP.landscape_id.isin(OW)],NPM=ALL[~ALL.family.isin(['Phyllostomidae','Molossidae'])],VE=ALL[ALL.family=='Vespertilionidae'],RECB=d[(d.method=='acoustic')&(d.invertebrate_diet.fillna(100)>=90)&(d.landscape_id!='Greensboro')],CAP=CAP,PH=CAP[CAP.family=='Phyllostomidae'],REC=REC,ALL=ALL,NP=ALL[ALL.family!='Phyllostomidae'])
F0=pd.read_csv('../all_families_v1/results/finger_values.csv').set_index('taxon_key'); OA=OLD.assign(bone=OLD.taxon_key.map(F0[F0.level<=3].log_ratio))
NEW4=prep(pd.read_csv('inputs/surveys.csv')); NEW=NEW4.copy(); NEW.loc[NEW.bone_level>3,'bone']=np.nan; ALT=prep(pd.read_csv('inputs/surveys_ranges_not_merged.csv')); ALT.loc[ALT.bone_level>3,'bone']=np.nan
V={'complete, all finger levels':(sets(NEW4),sets(NEW4)),'before':(sets(OLD),sets(prep(OA))),'complete':(sets(NEW),sets(NEW)),'complete, ranges not merged':(sets(ALT),sets(ALT))}
Q=[('order, captures','CAP','ORDER'),('order, recordings','REC','ORDER'),('bone, all families','ALL','bone'),('bone, without Phyllostomidae','NP','bone'),('bone, Phyllostomidae','PH','bone'),('bone, insect-eater recordings','REC','bone'),('bone, Europe recordings','EU','bone'),('bone, Old World captures','OW','bone'),('bone, without Phyllostomidae and Molossidae','NPM','bone'),('bone, Vespertilionidae','VE','bone'),('voice, insect-eater recordings','REC','voice'),('peak frequency, insect-eater recordings','REC','peak'),('voice, Phyllostomidae','PH','voice'),('peak frequency, Phyllostomidae','PH','peak'),('wing aspect, all','ALL','ar'),('wing aspect, Phyllostomidae','PH','ar'),('wing aspect, insect-eater recordings','REC','ar'),('wing loading, all','ALL','wl'),('wing loading, Phyllostomidae','PH','wl'),('wing loading, insect-eater recordings','REC','wl'),('mass, all','ALL','mass'),('mass, Phyllostomidae','PH','mass'),('mass, insect-eater recordings','REC','mass'),('forearm, Phyllostomidae','PH','fa'),('plant food, Phyllostomidae','PH','plant'),('fruit-eater, Phyllostomidae','PH','fruit')]
for nm,s,x in Q:
    for v,(a,b) in V.items():
        if v.endswith('levels') and x!='bone': continue
        d=(b if s in('ALL','NP','NPM','VE') or x=='bone' else a)[s if not(x=='bone' and s=='REC') else 'RECB']
        if x!='ORDER' and x not in d: continue
        try:
            r=repeat(d,n=999) if x=='ORDER' else synth(d,x,n=N0)
            O.append(dict(result=nm,table=v,**{c:r.get(c) for c in('k','species','positive','rho','lo','hi','I2','p_shuffle','p_tree')}))
        except Exception as e: print(nm,v,repr(e)[:90])
O=pd.DataFrame(O); O.to_csv('results/recomputed.csv',index=False); pd.set_option('display.width',240); print(O.round(3).to_string())
