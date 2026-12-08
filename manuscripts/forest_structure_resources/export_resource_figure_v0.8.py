"""Fig. S8 from verified original report numbers; no ecological model fitting."""
from pathlib import Path
import hashlib,json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
HERE=Path(__file__).resolve().parent
source=HERE/'RESOURCE_FIGURE_INPUT_v0.8.json'
d=json.loads(source.read_text())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
blue='#315B8A';teal='#19867B';gray='#A3A7AD';orange='#B97A39'
fig,axs=plt.subplots(2,2,figsize=(180/25.4,170/25.4),layout='constrained')
def panel(ax,name):
    ax.text(-.12,1.055,name,transform=ax.transAxes,fontsize=11,fontweight='bold',va='bottom')
ax=axs[0,0];panel(ax,'A')
rows=d['prediction_components']
labels=['Local prey vs\nforest mean','Fruit VOC vs\nplant tree + abundance']
common=[100*(1-r['common_model']/r['common_base']) for r in rows]
center=[100*(1-r['center_model']/r['center_base']) for r in rows]
x=np.arange(2)
ax.bar(x-.19,common,.36,color=blue,label='Common')
ax.bar(x+.19,center,.36,color=teal,label='Centered')
v=100*(1-rows[1]['center_model']/rows[1]['center_intercept'])
ax.scatter([1.19],[v],marker='D',s=30,color=orange,label='Centered vs species intercept',zorder=3)
ax.axhline(0,color='gray',lw=.7)
ax.set_xticks(x,labels);ax.set_ylabel('Within-comparison MSE gain (%)')
ax.set_ylim(-14,35);ax.legend(frameon=False,fontsize=6.6,loc='upper right')
ax.set_title('Shared and relative prediction',fontsize=8)
ax=axs[0,1];panel(ax,'B')
for y,r in enumerate(d['joint_overlap']):
    assert 0<=r['lower']<=r['upper']<=1
    ax.hlines(y,r['lower'],r['upper'],color=blue,lw=3)
    ax.scatter([r['lower'],r['upper']],[y,y],c=blue,s=16)
    if r['separable'] is not None:
        assert r['lower']<=r['separable']<=r['upper']+1e-12
        ax.scatter(r['separable'],y,color=orange,marker='D',s=28,zorder=3)
ax.scatter([],[],color=orange,marker='D',s=28,label='Separable assumption')
ax.set_yticks(range(3),['No height constraint','Both upper shares .5','Opposed .25/.75'])
ax.invert_yaxis();ax.set_xlim(-.005,.168)
ax.set_xlabel('Weighted pairwise joint overlap')
ax.set_title('Conditional bounds, not confidence intervals',fontsize=8)
ax.legend(frameon=False,fontsize=7,loc='lower right')
ax=axs[1,0];panel(ax,'C')
r=d['inventory'];assert r[0]['value']==100 and r[1]['value']>r[2]['value']
ax.barh(range(3),[q['value'] for q in r],color=[gray,blue,teal])
for i,q in enumerate(r):ax.text(q['value']+1.1,i,f"{q['value']:.1f}",va='center',fontsize=8)
ax.set_yticks(range(3),[q['label'] for q in r]);ax.invert_yaxis();ax.set_xlim(0,112)
ax.set_xlabel('Effective carrier-label inventory\n(global planar scenario = 100)')
ax.set_title('Geographic and layer conditioning',fontsize=8)
ax=axs[1,1];panel(ax,'D')
r=d['fd_scenario']
ax.bar(range(len(r)),[q['beta_pct'] for q in r],color=[gray,blue,teal,teal,teal,orange,orange])
ax.set_xticks(range(len(r)),[q['model'] for q in r]);ax.set_ylabel('Median between-layer Rao / gamma (%)')
ax.set_xlabel('Conditional model (assumed upper mass .5)')
ax.set_title('Range-positive weights: scenario sensitivity',fontsize=8);ax.set_ylim(0,13)
out=HERE/'figures_v0.8';out.mkdir(exist_ok=True)
fig.savefig(out/'FigS8_resource_access.svg',facecolor='white')
fig.savefig(out/'FigS8_resource_access.png',dpi=600,facecolor='white')
plt.close(fig)
im=Image.open(out/'FigS8_resource_access.png').convert('RGB')
im.save(out/'FigS8_resource_access.tiff',compression='tiff_lzw',dpi=(600,600))
receipt={'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'source_pins':d['sources'],'component_gains':{'common':common,'centered':center,'VOC_center_vs_intercept':v},'files':{f.name:{'bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()} for f in out.iterdir()},'dimensions_px':list(im.size),'dpi':600,'new_fits':0}
(HERE/'RESOURCE_FIGURE_RECEIPT_v0.8.json').write_text(json.dumps(receipt,indent=2)+'\n')
print('FIGURE_S8',json.dumps(receipt),flush=True)
