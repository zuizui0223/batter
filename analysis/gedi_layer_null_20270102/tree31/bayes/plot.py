import pandas as pd,matplotlib.pyplot as plt
p=pd.read_csv('posterior.csv').set_index(['model','term'])
plt.rcParams.update({'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'font.size':10})
fig,ax=plt.subplots(2,2,figsize=(11,6.5));fig.subplots_adjust(left=.16,right=.96,wspace=.72,hspace=.7,top=.84,bottom=.16)
fig.text(.04,.94,'Vertical sorting across forest bat communities',fontsize=18,weight='bold')
def draw(a,title,labels,pairs,xl,k=100):
 a.axvline(0,color='#bcbcbc',lw=1)
 for j,pair in enumerate(pairs):
  r=p.loc[pair]; c=['#04786e','#b14a30','#46698b','#554688'][j]
  a.plot([k*r.lo,k*r.hi],[j,j],lw=2,color=c);a.scatter(k*r['median'],j,s=38,color=c)
 a.set_yticks(range(len(labels)),labels);a.set_ylim(len(labels)-.5,-.5);a.set_title(title,loc='left',weight='bold',pad=12);a.set_xlabel(xl);a.tick_params(axis='y',length=0)
traits=['Wing digit ratio','Lower frequency','Longer call']
draw(ax[0,0],'A    Within-forest ranks  ·  22 forests',traits,[('meta_all',x) for x in ['wing','low','long']],'Pooled Spearman correlation',1)
draw(ax[0,1],'B    Trait × heterogeneity  ·  20 forests',traits,[('method_mixed',x+'_by_mosaic') for x in ['wing','low','long']],'Interaction in upper use (pp)')
draw(ax[1,0],'C    Lower frequency  ·  20 forests',['Less variable (−1 SD)','More variable (+1 SD)'],[('method_mixed','low_at_'+i) for i in ['-1','1']],'Change in upper use (pp per SD)')
draw(ax[1,1],'D    Community separation  ·  20 forests',['Profile variation','Effective layers','Acoustic FD','Wing FD'],[('main',x) for x in ['mosaic','layers','sound_both','wing_both']],'Change in mean separation (pp per SD)')
fig.text(.04,.035,'Dots show posterior medians and bars show 95% credible intervals. Heterogeneity measures variation in vertical vegetation profiles among GEDI footprints.',fontsize=9)
fig.savefig('Bayes.pdf',metadata={'CreationDate':None})
