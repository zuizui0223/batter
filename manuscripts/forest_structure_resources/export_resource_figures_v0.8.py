"""Export supplemental figures S8–S9 from verified decision-text extraction; no new fits."""
from pathlib import Path
import json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
HERE=Path(__file__).resolve().parent
src=HERE/'RESOURCE_FIGURE_INPUT_v0.8.json'
d=json.loads(src.read_text())
assert d['extraction_check']['finite_values']==74
assert np.isfinite(d['prey']+d['cue']+d['scent']+d['inventory']+d['shared_rank']+d['bounds']).all()
assert abs(d['prey'][5]-.788642)<1e-10 and abs(d['inventory'][-1]-46.618)<1e-10
assert all(abs(q['delta']-q['expected']-q['excess'])<.00015 for q in d['field'])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
blue='#315B8A';teal='#19867B';gray='#9A9FA5';orange='#B97A39'
out=HERE/'figures_v0.8';out.mkdir(exist_ok=True)
def panel(ax,l):ax.text(-.10,1.04,l,transform=ax.transAxes,fontsize=11,fontweight='bold',va='bottom')
def save(fig,name):
    fig.savefig(out/(name+'.svg'),facecolor='white')
    fig.savefig(out/(name+'.png'),dpi=600,facecolor='white')
    plt.close(fig)
    im=Image.open(out/(name+'.png')).convert('RGB')
    im.save(out/(name+'.tiff'),compression='tiff_lzw',dpi=(600,600))
    return list(im.size)
fig,axes=plt.subplots(3,2,figsize=(180/25.4,200/25.4),layout='constrained',gridspec_kw={'height_ratios':[1.3,1,1.4]})
ax=axes[0,0];panel(ax,'A')
p=d['prey'];s=d['scent']
gains=[100*(p[2]-p[4])/p[2],100*(p[3]-p[5])/p[3],100*(s[0]-s[1])/s[0],100*(s[4]-s[3])/s[4]]
ax.barh(range(4),gains,color=[gray,teal,blue,gray])
ax.set_yticks(range(4),['Local prey: common','Local prey: centered','VOC: common','VOC: centered vs I']);ax.invert_yaxis();ax.axvline(0,color='gray',lw=.7)
ax.set_xlabel('MSE reduction vs own reference (%)')
ax.set_title('Different response scales and comparators',fontsize=8)
ax=axes[0,1];panel(ax,'B')
c=d['cue'];values=[100*c[0]/c[1],100*c[2]/c[3]]
ax.bar([0,1],values,width=.55,color=[gray,blue])
for i,v in enumerate(values):ax.text(i,v+2,f'{v:.1f}%',ha='center',fontsize=8)
ax.set_xticks([0,1],['Simple','Complex']);ax.set_ylim(0,100);ax.set_ylabel('Scented first choices (%)');ax.set_title('12 bats; repeated choices',fontsize=8)
ax=axes[1,0];panel(ax,'C')
vals=d['inventory'];ax.bar(range(3),vals,color=[gray,blue,teal],width=.6)
for i,v in enumerate(vals):ax.text(i,v+3,f'{v:.1f}',ha='center',fontsize=8)
ax.set_xticks(range(3),['Global list\nplanar','Native list\nplanar','Native list\nlayered']);ax.set_ylim(0,112);ax.set_ylabel('Carrier-label index (baseline 100)')
ax=axes[1,1];panel(ax,'D')
vals=d['shared_rank'];ax.barh(range(2),vals,color=[blue,orange],height=.5)
ax.set_yticks([0,1],['Primary (9 bats)','≥2 references (6 bats)']);ax.invert_yaxis();ax.set_xlim(0,108)
for i,v in enumerate(vals):ax.text(v+2,i,f'{v:.1f}%',va='center',fontsize=8)
ax.set_xlabel('Upper/lower top-carrier mismatch (%)')
ax.set_title('Shared labels only; changing roster',fontsize=8)
ax=axes[2,0];panel(ax,'E')
vals=d['bounds'];labs=['Coupled: .25–.75','Uncoupled: .25–.75','Coupled: .1–.9','Coupled: .01–.99','Narrow + odds 1/1.5–1.5','Narrow + odds .5–2']
ax.barh(range(6),vals,color=[teal,gray,teal,teal,orange,orange],height=.62)
ax.set_yticks(range(6),labs);ax.invert_yaxis();ax.set_xlim(0,55)
ax.set_xlabel('Strictly robust modeled pair order (%)')
ax.set_title('Chosen bounds, not confidence intervals',fontsize=8)
ax=axes[2,1];ax.axis('off')
ax.text(.02,.92,'Interpretation boundary',fontsize=10,fontweight='bold',transform=ax.transAxes)
ax.text(.02,.77,'A–B: source-specific recorded use\nand experimental cue choice.\nNo direct cross-source effect test.',transform=ax.transAxes,va='top',linespacing=1.5)
ax.text(.02,.36,'C–E: conditional scenarios.\nNo measured crop amount,\nflight access, service or compensation.',transform=ax.transAxes,va='top',linespacing=1.5)
dims={'FigS8_resources':save(fig,'FigS8_resources')}
fig,axes=plt.subplots(3,1,figsize=(180/25.4,177/25.4),layout='constrained',gridspec_kw={'height_ratios':[1.35,1,1]})
ax=axes[0];panel(ax,'A')
for key,label,col,ls in [('K','Phylogeny',gray,'--'),('W','Conventional wing',blue,'-'),('D','Digit',teal,'-'),('I','Digit × context',orange,'-')]:
    ax.plot([q['share'] for q in d['fd']],[q[key] for q in d['fd']],color=col,marker='o',ms=3,ls=ls,label=label)
ax.set_xticks([.25,.5,.75]);ax.set_xlabel('Imposed total upper share');ax.set_ylabel('Median between-layer Rao fraction (%)');ax.legend(frameon=False,ncol=2,fontsize=7);ax.set_title('Conditional physical-wing scenarios (616 cells)',fontsize=8)
ax=axes[1];panel(ax,'B')
for i,q in enumerate(d['field']):
    ax.barh(i-.16,q['delta'],height=.26,color=blue,label='Observed alpha contrast' if i==0 else None)
    ax.barh(i+.16,q['excess'],height=.26,color=teal,label='Excess vs allocation null' if i==0 else None)
ax.axvline(0,lw=.7,color='gray');ax.set_yticks([0,1],['Capture (4 forests)','Acoustic (5 forests)']);ax.invert_yaxis()
ax.set_xlabel('Upper-minus-lower wing alpha contrast (pp of gamma)');ax.legend(frameon=False,fontsize=7,loc='upper right');ax.set_title('Expanded measured non-donor roster; no robust primary gate',fontsize=8)
ax=axes[2];panel(ax,'C')
for i,q in enumerate(d['beta']):
    ax.hlines(i,*q['null_interval'],lw=2,color=gray)
    ax.scatter(q['null_mean'],i,c=gray,marker='|',s=55)
    ax.scatter(q['observed'],i,c=blue,s=28)
ax.axvline(0,lw=.7,ls='--',color='gray');ax.set_yticks(range(3),['Wing: climate','Wing: vertical','Joint specificity']);ax.invert_yaxis()
ax.set_xlabel('Original mapped functional-beta test statistic');ax.set_title('Restricted-label null intervals (not CIs); all Holm p = .6354',fontsize=8)
dims['FigS9_fd']=save(fig,'FigS9_fd')
receipt={'input_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'sources':d['sources'],'dimensions_px':dims,'dpi':600,'new_fits':0,'files':{f.name:{'bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()} for f in out.iterdir()}}
(HERE/'RESOURCE_FIGURE_RECEIPT_v0.8.json').write_text(json.dumps(receipt,indent=2)+'\n')
print('FIGURES_V08',json.dumps(receipt),flush=True)
