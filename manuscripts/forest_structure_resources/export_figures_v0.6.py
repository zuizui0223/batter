"""v0.6 figures from frozen result JSON only; no fitting. Run from any cwd."""
from pathlib import Path
import json,hashlib,csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
P=ROOT/'prospective'
OUT=HERE/'figures_v0.6'
OUT.mkdir(exist_ok=True)
sources={}
def load(path,sha):
    p=P/path;b=p.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes(1)+b).hexdigest()==sha,path
    sources[str(p.relative_to(ROOT))]=sha
    return json.loads(b)
c=load('phylogenetic_context_conservation/CAPTURE_PRIMARY.json','99d8eee406ef354eaed48ba1d383f5e0fccee550')
a=load('phylogenetic_context_conservation/ACOUSTIC_PRIMARY.json','2e34bba1a59ab78dd8b112711dd7d5201e771f75')
m=load('phylogenetic_context_conservation/MATCHED_RESULT.json','af7e7fd391dc23fad1d1d742447048a377882eeb')
p2=load('phylogenetic_gradient_pcc2/EXECUTED_SUMMARY.json','1b518eedfdd133b3340abd269da9f8005c168187')
p3=load('phylogenetic_geometry_pcc3/EXECUTED_SUMMARY.json','2d8f5e94549240955b0fc467f5fc96f6132483fa')
p4=load('phylogenetic_geometry_pcc3/PCC4_EXECUTED_SUMMARY.json','39e8c6fbe4b33f5812d651e3a3a2cde5f4cd942c')
p6=load('trait_context_attribution_pcc6/EXECUTED_SUMMARY.json','8aba24e245e36eaa3c099339b1279655091a253a')
r=load('cross_method_size_pcc10/MASS_REPAIR_SUMMARY.json','bd6db252a1a11574a150dac2765ae62e7eb360d6')['results']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','figure.dpi':150})
BLUE='#315B8A';TEAL='#19867B';GRAY='#A3A7AD';ORANGE='#B97A39'
def panel(ax,s):
    ax.text(-.13,1.06,s,transform=ax.transAxes,fontsize=11,fontweight='bold',va='top')
def save(fig,name):
    for ext in ['svg','png','tiff']:
        fig.savefig(OUT/(name+'.'+ext),dpi=600 if ext!='svg' else None,facecolor='white')
    plt.close(fig)
fig,axs=plt.subplots(3,1,figsize=(180/25.4,174/25.4),gridspec_kw={'height_ratios':[1.05,1.3,1.7]},layout='constrained')
ax=axs[0];panel(ax,'A')
components=[]
for x in [c,a]:
    t=np.array(x['models']['M1']['t']);share=t/t.sum()*100
    assert abs(share[4]/100-x['context_total_share'])<1e-10
    components.append([float(share[0]),float(share[4]),float(sum(share[1:4]))])
bottom=np.zeros(2)
for j,(lab,col) in enumerate([('Baseline phylogeny',BLUE),('Phylogenetic forest context',TEAL),('Other latent terms',GRAY)]):
    v=np.array(components)[:,j];ax.barh([0,1],v,left=bottom,color=col,label=lab,height=.45)
    for i,val in enumerate(v):
        if val>=12:ax.text(bottom[i]+val/2,i,f'{val:.1f}%',ha='center',va='center',color='white',fontsize=8)
    bottom+=v
ax.set_yticks([0,1],['Capture (89 taxa, 16 forests)','Acoustic (44 taxa, 9 forests)']);ax.invert_yaxis()
ax.set_xlim(0,100);ax.set_xlabel('Latent variance share (%)')
ax.legend(loc='upper center',bbox_to_anchor=(.5,1.34),ncol=3,frameon=False,fontsize=7)
ax.set_title('Model-based decomposition; capture reference p = 0.0002, acoustic p = 0.1623',fontsize=8,pad=8)
ax=axs[1];panel(ax,'B')
keys=['capture_5','capture_10','acoustic_5','acoustic_10'];matches=[]
for i,key in enumerate(keys):
    z=m[key];v=z['stat'];lo=min(q['stat'] for q in z['individual']);hi=max(q['stat'] for q in z['individual'])
    col=TEAL if key.startswith('capture') else GRAY
    ax.hlines(i,lo,hi,color=col,lw=2);ax.scatter(v,i,color=col,s=27,zorder=3)
    matches.append(dict(key=key,r=v,lo=lo,hi=hi,p=z['permutation']['p'],pairs=z['pairs']))
    ax.text(.405,i,f"p = {z['permutation']['p']:.4f}; {z['pairs']} pairs",va='center',fontsize=7)
ax.axvline(0,color='gray',lw=.7,ls='--')
ax.set_yticks(range(4),['Capture ≥5','Capture ≥10','Acoustic ≥5','Acoustic ≥10']);ax.invert_yaxis();ax.set_xlim(-.03,.58)
ax.set_xlabel('Matched change correlation (range across 20 trees, not CI)')
ax=axs[2];panel(ax,'C')
grad=[]
for name,one,five in [('Density contrast (11 forests)',p2['one'],p2['five']),('Canopy height (11 forests)',p3['rosters']['common']['one'],p3['rosters']['common']['five']),('Canopy height (13 forests)',p3['rosters']['expanded']['one'],p3['rosters']['expanded']['five']),('Canopy-top roughness (13 forests)',p4['one'],p4['five'])]:
    vals=[]
    for design,z in [('single',one),('five',five)]:
        u=z['means']['ce'];g=100*(u['A']-u['C'])/u['A'];vals.append(g if abs(u['A']-u['C'])>1e-6 else 0)
        grad.append(dict(axis=name,design=design,base=u['A'],slope=u['C'],gain_pct=vals[-1]))
    j=len(grad)//2-1
    for off,v,col,marker in [(-.14,vals[0],BLUE,'o'),(.14,vals[1],GRAY,'s')]:
        ax.scatter(v,j+off,color=col,marker=marker,s=30,zorder=3)
ax.axvline(0,ls='--',lw=.7,color='gray');ax.set_yticks(range(4),[g['axis'] for g in grad[::2]]);ax.invert_yaxis()
ax.set_xlim(-4,6);ax.set_xlabel('Cross-entropy reduction (%) vs matched baseline')
ax.scatter([],[],color=BLUE,label='Single forest held',marker='o');ax.scatter([],[],color=GRAY,label='Five forests held',marker='s');ax.legend(loc='lower right',frameon=False,fontsize=7)
save(fig,'Fig5_context')

fig,axs=plt.subplots(2,2,figsize=(180/25.4,145/25.4),layout='constrained')
ax=axs[0,0];panel(ax,'A')
sh=[]
for i,tag in enumerate(['primary','min10','cap100']):
    for j,bg in enumerate(['N','R']):
        z=p6['results'][tag]['summary'][bg]['metrics']['ce'];v=z['shapley']
        assert abs(sum(v.values())-z['gain'])<1e-12
        sh.append(dict(condition=tag,background=bg,**v))
for i,z in enumerate(sh):
    for off,k,col in [(-.2,'AR',BLUE),(0,'PF',GRAY),(.2,'mass',TEAL)]:ax.scatter(z[k]*1000,i+off,s=18,c=col)
ax.set_yticks(range(6),['Primary N','Primary R','Min10 N','Min10 R','Cap100 N','Cap100 R']);ax.invert_yaxis()
ax.axvline(0,lw=.7,ls='--',color='gray');ax.set_xlabel('Shapley CE gain (× 0.001)')
for k,col in [('AR',BLUE),('PF',GRAY),('Mass',TEAL)]:ax.scatter([],[],c=col,label=k,s=18)
ax.legend(frameon=False,ncol=3,loc='lower right',fontsize=7)
ax=axs[0,1];panel(ax,'B')
coefs=[]
for label,z in [('Mass × canopy',r['pcc7']['primary']['full']['B']),('Effort adjusted',r['pcc9']['effort']['primary']['full']['E1']),('Height subset',r['pcc9']['height']['primary']['full']['H0']),('Net height adjusted',r['pcc9']['height']['primary']['full']['H1']),('Relative net height',r['pcc9']['height']['primary']['full']['H2'])]:
    d=z['coefs']['mass:canopy'];coefs.append(dict(label=label,**d))
for i,z in enumerate(coefs):
    ax.hlines(i,z['lo'],z['hi'],color=BLUE,lw=1.5);ax.scatter(z['estimate'],i,color=BLUE,s=25)
ax.axvline(0,color='gray',lw=.7,ls='--');ax.set_yticks(range(len(coefs)),[z['label'] for z in coefs]);ax.invert_yaxis()
ax.set_xlabel('Standardized coefficient (conditional 95% interval)')
ax=axs[1,0];panel(ax,'C')
gains=[]
for label,arm,des,x,y in [('Mass block, single','pcc7','one','A','B'),('Mass block, five','pcc7','five','A','B'),('Effort term, single','effort','one','E0','E1'),('Effort term, five','effort','five','E0','E1'),('Net height, single','height','one','H0','H1'),('Relative net height, single','height','one','H0','H2')]:
    z=r['pcc7']['primary'] if arm=='pcc7' else r['pcc9'][arm]['primary']
    m0=z['holds'][des]['summary']['means']['mse'];g=100*(m0[x]-m0[y])/m0[x]
    gains.append(dict(label=label,base=m0[x],alternative=m0[y],gain=g))
ax.barh(range(len(gains)),[z['gain'] for z in gains],color=[TEAL if z['gain']>0 else GRAY for z in gains])
ax.set_yticks(range(len(gains)),[z['label'] for z in gains]);ax.invert_yaxis();ax.axvline(0,lw=.7,color='gray')
ax.set_xlabel('Held-forest MSE reduction (%)')
ax=axs[1,1];panel(ax,'D')
ax.axis('off')
ax.text(0,.92,'Observation boundary',fontsize=10,fontweight='bold',transform=ax.transAxes)
ax.text(0,.78,'Capture–acoustic overlap:\n3 forest–species combinations\n(no concurrent calibrated campaign)',transform=ax.transAxes,va='top',linespacing=1.5)
ax.text(0,.38,'Yoh: 287,699 classified passes\n2,664 groups exactly reconciled\nNo explicit zero or effort denominator',transform=ax.transAxes,va='top',linespacing=1.5)
save(fig,'FigS6_candidates')
receipt={'sources':sources,'data':{'variance_shares':components,'matched':matches,'gradients':grad,'shapley':sh,'corrected_coefficients':coefs,'held_mse_gains':gains},'files':{f.name:{'bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()} for f in OUT.iterdir() if f.is_file()},'new_model_fits':0}
(HERE/'FIGURE_RECEIPT_v0.6.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
print('FIGURES',json.dumps(receipt,allow_nan=False),flush=True)
