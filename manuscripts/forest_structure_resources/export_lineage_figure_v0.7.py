"""Supplementary figure S7, source-verified extracted values, no model refit."""
from pathlib import Path
import json,hashlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
HERE=Path(__file__).resolve().parent
source=HERE/'LINEAGE_FIGURE_INPUT_v0.7.json'
d=json.loads(source.read_text())
r=d['clade_reconstruction']; w=d['wing_label_loss']; a=d['old_pair_age']
assert [q['age'] for q in r]==[5,10,20,40]
assert all(0<=q[k]<=1 for q in r for k in ['broad','no_split','common_strategy','common_wing','common_mass'])
assert all(q['lo']<=q['estimate']<=q['hi'] for q in a)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
blue='#315B8A';teal='#19867B';gray='#9A9FA5';orange='#B97A39'
fig,axes=plt.subplots(3,1,figsize=(180/25.4,188/25.4),gridspec_kw={'height_ratios':[1.7,1,1.2]},layout='constrained')
def panel(ax,label):ax.text(-.08,1.04,label,transform=ax.transAxes,fontsize=11,fontweight='bold')
ax=axes[0];panel(ax,'A')
for key,lab,col,style in [('broad','Broad strategy (1,034 taxa)',blue,'--'),('no_split','No-split strategy (998 taxa)',gray,':'),('common_strategy','Strategy (234 shared taxa)',blue,'-'),('common_wing','Wings (234 shared taxa)',teal,'-'),('common_mass','Mass (234 shared taxa)',orange,'-')]:
    ax.plot([q['age'] for q in r],[q[key]*100 for q in r],marker='o',ms=3,color=col,ls=style,label=lab)
ax.set_xticks([5,10,20,40]);ax.set_ylim(55,101);ax.set_ylabel('Reconstruction loss reduction (%)');ax.set_xlabel('Dated clade cut (Ma)')
ax.legend(frameon=False,ncol=2,loc='lower left',fontsize=7)
ax.set_title('Known mapped clade composition, not occurrence prediction',fontsize=8)
ax=axes[1];panel(ax,'B')
for i,q in enumerate(w):
    ax.plot([q['wing'],q['baseline']],[i,i],color='#C4C6C8',lw=2,zorder=1)
    ax.scatter(q['baseline'],i,color=gray,s=32,zorder=3)
    ax.scatter(q['wing'],i,color=blue,s=32,zorder=3)
    ax.text(q['baseline']+.015,i,f"{q['baseline']:.3f}",va='center',fontsize=7)
    ax.text(q['wing']-.015,i,f"{q['wing']:.3f}",ha='right',va='center',fontsize=7)
ax.set_yticks([0,1],[q['label'] for q in w]);ax.invert_yaxis();ax.set_xlim(0,.85)
ax.scatter([],[],c=gray,label='Baseline');ax.scatter([],[],c=blue,label='+ conventional wings');ax.legend(frameon=False,ncol=2,loc='upper center',bbox_to_anchor=(.5,1.43),fontsize=7)
ax.set_xlabel('Joint region-and-family-held label log loss')
ax=axes[2];panel(ax,'C')
labels=['Capture ≥5 (17 forests, 92 taxa)','Capture ≥10 (16 forests, 65 taxa)','Acoustic ≥5 (9 forests, 44 taxa)']
for i,q in enumerate(a):
    col=teal if i<2 else gray
    ax.hlines(i,q['lo'],q['hi'],color=col,lw=2);ax.scatter(q['estimate'],i,color=col,s=30,zorder=3)
    ax.text(.232,i,f"{q['estimate']:.3f}",ha='right',va='center',fontsize=7)
ax.set_yticks(range(3),labels);ax.invert_yaxis();ax.axvline(0,color='gray',lw=.8,ls='--');ax.set_xlim(-.115,.255)
ax.set_xlabel('Old-pair slope (corrected squared log-odds difference / Myr)')
ax.set_title('Original forest/species bootstrap interval endpoints',fontsize=8)
out=HERE/'figures_v0.7';out.mkdir(exist_ok=True)
fig.savefig(out/'FigS7_lineage.svg',facecolor='white')
fig.savefig(out/'FigS7_lineage.png',dpi=600,facecolor='white')
plt.close(fig)
im=Image.open(out/'FigS7_lineage.png').convert('RGB')
im.save(out/'FigS7_lineage.tiff',compression='tiff_lzw',dpi=(600,600))
receipt={'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'sources':d['sources'],'files':{f.name:{'bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()} for f in out.iterdir()},'dimensions_px':list(im.size),'dpi':600,'new_fits':0}
(HERE/'LINEAGE_FIGURE_RECEIPT_v0.7.json').write_text(json.dumps(receipt,indent=2)+'\n')
print('FIGURE_S7',json.dumps(receipt),flush=True)
