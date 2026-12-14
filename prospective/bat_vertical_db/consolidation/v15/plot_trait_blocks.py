#!/usr/bin/env python3
"""Plot only complete, independently checked v15 trait-block results."""
from __future__ import annotations
import argparse
import csv
import datetime as dt
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

HERE = Path(__file__).resolve().parent
SCENARIOS = ('nominal_6_7', 'ratio_1', 'ratio_5_7')
COLORS = {'nominal_6_7':'#37466F', 'ratio_1':'#138878', 'ratio_5_7':'#C37628'}
LABELS = {'nominal_6_7':'Effort 6/7 (nominal)', 'ratio_1':'Effort 1', 'ratio_5_7':'Effort 5/7'}
MODE = 'leave_landscape_and_panel_genera'
CONTRASTS = (
    ('wing_beyond_acoustics_and_diet', 'W beyond plant diet + PF', 'TD − DA', 'Primary'),
    ('acoustics_beyond_wing_and_diet', 'PF beyond plant diet + W', 'TD − DW', 'Primary'),
    ('wing_beyond_diet', 'W beyond plant diet', 'DW − D', 'Secondary'),
    ('acoustics_beyond_diet', 'PF beyond plant diet', 'DA − D', 'Secondary'),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def read_csv(path):
    with Path(path).open(newline='') as stream:
        return list(csv.DictReader(stream))


def verified_inputs(folder):
    score = read_json(folder/'scoring_receipt.json')
    independent = read_json(folder/'numerical_readback.json')
    execution = read_json(folder/'execution_completeness.json')
    require(independent['status'] == 'PASS_ALL_216_FITS_AND_PAIRED_TRAIT_BLOCK_SCORES'
            and independent['fits_verified'] == 216, 'All independent checks must pass before plotting')
    require(execution['expected_fits'] == execution['diagnostic_passed_fits'] == 216,
            'Incomplete fresh fit set')
    require(score['scorer_sha256'] == sha(HERE/'summarize_trait_blocks.py')
            and independent['verifier_sha256'] == sha(HERE/'verify_trait_blocks.py'), 'Reader source changed')
    require(score['outputs'] == independent['verified_score_outputs'], 'Score and independent output pins differ')
    for name, pin in score['outputs'].items():
        require(Path(name).name == name and sha(folder/name) == pin, 'Verified output changed: '+name)
    comparisons = read_csv(folder/'model_comparison.csv')
    local = read_csv(folder/'per_landscape_comparisons.csv')
    require(len(comparisons) == 108 and len(local) == 840, 'Unexpected complete comparison roster')
    return comparisons, local, dict(scoring_receipt_sha256=sha(folder/'scoring_receipt.json'),
                                    independent_readback_sha256=sha(folder/'numerical_readback.json'),
                                    inputs={name:sha(folder/name) for name in [
                                        'model_comparison.csv', 'per_landscape_comparisons.csv',
                                        'execution_completeness.json']})


def style():
    plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':10,
                         'axes.titlesize':12, 'axes.labelsize':10,
                         'axes.spines.top':False, 'axes.spines.right':False,
                         'axes.edgecolor':'#B6BDC5', 'axes.labelcolor':'#253344',
                         'text.color':'#253344', 'xtick.color':'#4F5C69', 'ytick.color':'#4F5C69',
                         'figure.facecolor':'white', 'axes.facecolor':'white',
                         'pdf.fonttype':42, 'savefig.facecolor':'white'})


def legend(fig):
    handles = [Line2D([0],[0],marker='o',color=COLORS[s],lw=1.6,markersize=6,label=LABELS[s])
               for s in SCENARIOS]
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(.59,.90),
               ncol=3, frameon=False, fontsize=10)


def axis_base(ax):
    ax.axvline(0, color='#7E8993', lw=1, linestyle='--', zorder=0)
    ax.grid(axis='x', color='#E8ECF0', lw=.8)
    ax.set_axisbelow(True)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0)


def save(fig, out, stem, title):
    paths=[]
    for ext in ('png','pdf'):
        p=out/(stem+'.'+ext)
        kwargs={'dpi':200, 'bbox_inches':'tight', 'pad_inches':.2}
        if ext=='pdf':
            kwargs['metadata']={'Title':title, 'Author':'BatVerticalDB', 'CreationDate':None, 'ModDate':None}
        fig.savefig(p, **kwargs)
        paths.append(p)
    plt.close(fig)
    return paths


def genus_figure(rows, out):
    subset=[r for r in rows if r['target_group']=='all_forests' and r['mode']==MODE]
    idx={(r['scenario_id'],r['comparison']):r for r in subset}
    require(len(idx)==len(subset)==12 and all(int(r['landscapes'])==11 and int(r['test_rows'])==73 for r in subset),
            'Genus plot target roster differs')
    fig, axes=plt.subplots(1,2,figsize=(12.7,6.9),sharey=True)
    fig.subplots_adjust(left=.285,right=.98,bottom=.23,top=.78,wspace=.25)
    fig.suptitle('Which trait block adds predictive information?', x=.04, y=.99, ha='left',
                 fontsize=18,fontweight='bold')
    fig.text(.04,.93,'Held forests and genera · 73 capture pairs · 11 equally weighted forests',fontsize=11)
    legend(fig)
    metrics=[('logscore_gain',1.,'Mixture log-score gain (primary endpoint)'),
             ('absolute_error_reduction',100.,'MAE reduction (percentage points)')]
    for ax,(prefix,scale,label) in zip(axes,metrics):
        axis_base(ax)
        for i,(name,_,_,_) in enumerate(CONTRASTS):
            for j,s in enumerate(SCENARIOS):
                r=idx[s,name]; y=i+(j-1)*.18
                value=float(r[prefix+'_mean'])*scale
                lo=float(r[prefix+'_descriptive_paired_bootstrap_lower_95'])*scale
                hi=float(r[prefix+'_descriptive_paired_bootstrap_upper_95'])*scale
                require(np.isfinite([value,lo,hi]).all() and lo<=hi, 'Invalid interval')
                ax.hlines(y,lo,hi,color=COLORS[s],lw=1.6,zorder=2)
                ax.scatter([value],[y],color=COLORS[s],s=34,zorder=3,edgecolor='white',linewidth=.4)
        ax.axhline(1.5,color='#CAD2DA',lw=.8)
        ax.set_xlabel(label+'\nPositive values favor the added block')
        ax.set_ylim(3.5,-.6)
    axes[0].set_yticks(range(4), [text+'\n'+short+' · '+role for _,text,short,role in CONTRASTS])
    fig.text(.04,.095,'W = forearm length, two digit/forearm ratios, and aspect ratio (4 columns). PF = peak frequency (1 column).',fontsize=9.4)
    fig.text(.04,.057,'Dots: equal-forest mean. Lines: descriptive 95% paired forest-bootstrap interval (10,000 resamples).',fontsize=9.4)
    fig.text(.04,.019,'Correlated blocks; conditional increments are not an additive partition. Effort scenarios reuse the same observations.',fontsize=9.4)
    return save(fig,out,'bat_vertical_v15_trait_blocks_genus','BatVerticalDB v15 conditional trait-block increments')


def forest_figure(rows,out):
    names=[c[0] for c in CONTRASTS[:2]]
    subset=[r for r in rows if r['target_group']=='all_forests' and r['mode']==MODE and r['comparison'] in names]
    idx={(r['scenario_id'],r['comparison'],r['landscape_id']):r for r in subset}
    forests=sorted({r['landscape_id'] for r in subset})
    require(len(idx)==len(subset)==66 and len(forests)==11, 'Per-forest roster differs')
    fig,axes=plt.subplots(1,2,figsize=(12.7,8.1),sharey=True)
    fig.subplots_adjust(left=.20,right=.98,bottom=.17,top=.78,wspace=.24)
    fig.suptitle('Conditional gains across held forests',x=.04,y=.99,ha='left',fontsize=18,fontweight='bold')
    fig.text(.04,.94,'Genus holdout · primary mixture log score · all 11 eligible forests retained',fontsize=11)
    legend(fig)
    values=[float(r['logscore_gain']) for r in subset]
    lo,hi=min(values),max(values); span=max(hi-lo,.05)
    for ax,(name,text,short,_) in zip(axes,CONTRASTS[:2]):
        axis_base(ax); ax.set_title(text+'\n'+short,pad=12)
        for i,f in enumerate(forests):
            if f=='Guaribas_SEMA3': ax.axhspan(i-.48,i+.48,color='#F6EBDC',zorder=-1)
            for j,s in enumerate(SCENARIOS):
                val=float(idx[s,name,f]['logscore_gain'])
                ax.scatter([val],[i+(j-1)*.18],s=31,color=COLORS[s],zorder=2)
        ax.set_xlim(min(lo-.08*span,-.02),max(hi+.08*span,.02))
        ax.set_xlabel('Mixture log-score gain\nPositive values favor the added block')
        ax.set_ylim(10.6,-.6)
    axes[0].set_yticks(range(11),[f.replace('_',' ') for f in forests])
    fig.text(.04,.075,'Each dot is one forest mean after equal weighting of its panels. The highlighted forest has the effort overlay.',fontsize=9.5)
    fig.text(.04,.035,'Guaribas may remain in training when another forest is held out. These are observed capture allocations, not occupancy.',fontsize=9.5)
    return save(fig,out,'bat_vertical_v15_trait_blocks_by_forest','BatVerticalDB v15 forest-level conditional log-score gains')


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--readback-dir',type=Path,required=True)
    ap.add_argument('--out-dir',type=Path)
    args=ap.parse_args()
    rows,local,pins=verified_inputs(args.readback_dir)
    out=args.out_dir or args.readback_dir/'figures';out.mkdir(parents=True,exist_ok=True)
    style();paths=genus_figure(rows,out)+forest_figure(local,out)
    receipt=dict(status='PLOTTED_INDEPENDENTLY_VERIFIED_V15_RESULTS',generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                 plotter_sha256=sha(__file__),matplotlib_version=matplotlib.__version__,**pins,
                 outputs={p.name:dict(sha256=sha(p),bytes=p.stat().st_size) for p in paths},model_fitted=False,
                 scope='Prespecified genus holdout; all scenarios and contrasts shown; no result-dependent selection')
    (out/'FIGURE_RECEIPT.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(status=receipt['status'],figures=len(paths),out_dir=str(out))))


if __name__=='__main__':
    main()
