from common import *
show=lambda R:print(pd.DataFrame(R).round(4).to_string())
R=[test(ie,'lb','VOICE main'),test(ie[ie.landscape_id!='Limousin'],'lb','voice, no Limousin'),test(ie[ie.landscape_id=='Limousin'],'lb','voice, Limousin alone'),test(ac[ac.inv>=90],'lb','voice + Greensboro'),test(ie[(ie.n>=10)|ie.n.isna()],'lb','voice n>=10'),test(ie,'lb','voice given pitch',extra='lp'),
 test(ie[ie.landscape_id.isin(['Amana','BDFFP','Nouragues'])],'lb','voice Amazonia'),test(ie[~ie.landscape_id.isin(['Amana','BDFFP','Nouragues'])],'lb','voice Europe'),test(ie[ie.genus!='myotis'],'lb','voice no Myotis')]
for f_ in ie.landscape_id.unique(): R.append(test(ie[ie.landscape_id!=f_],'lb','voice minus '+f_,1999))
V=pd.DataFrame(R); V.to_csv(OUT/'q2_voice.csv',index=False); show(R)
z=ie[(ie.landscape_id=='Limousin')&ie.lb.notna()]; r=spearmanr(z.lb,z.q); print('Limousin rho narrow band ~ upper share',r.statistic.round(3),'p two-sided',r.pvalue.round(3),'n',len(z))
R=[]
for lab,x in [('',ph),(', 4 out',ph[~ph.landscape_id.isin(bad)]),(', n>=10',ph[ph.n>=10])]:
    R+=[test(x,'lr','FINGER phyllostomids'+lab),test(x[x.g=='animal'],'lr','animal-eating'+lab),test(x[x.g=='fruit'],'lr','fruit-eating'+lab),test(x[(x.g=='fruit')&(x.genus!='carollia')],'lr','fruit no Carollia'+lab)]
R+=[test(ca,'lr','all captured'),test(ph,'lb','phyllostomids by voice'),test(ie,'lr','insect-eaters by finger')]
pd.DataFrame(R).to_csv(OUT/'q3_finger.csv',index=False); show(R)
