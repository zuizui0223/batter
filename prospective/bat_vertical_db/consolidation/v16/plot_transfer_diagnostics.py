#!/usr/bin/env python3
"""Render v16 figures only after independent numerical verification."""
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

HERE=Path(__file__).resolve().parent
MODE='leave_landscape_and_panel_genera'
SCENARIOS=('nominal_6_7','ratio_1','ratio_5_7')
COLORS={'nominal_6_7':'#33466C','ratio_1':'#128679','ratio_5_7':'#C97D2B'}
LABELS={'nominal_6_7':'Effort 6/7 (nominal)','ratio_1':'Effort 1','ratio_5_7':'Effort 5/7'}


def require(ok,message):
    if not ok: raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def rows(path):
    with Path(path).open(newline='') as f:return list(csv.DictReader(f))


def checked(folder):
    score=read_json(folder/'diagnostics_receipt.json')
    independent=read_json(folder/'numerical_readback.json')
    require(score['status']=='COMPLETE_RETROSPECTIVE_TRANSFER_DOMAIN_DIAGNOSTICS','Diagnostics incomplete')
    require(independent['status']=='PASS_INDEPENDENT_TRANSFER_DOMAIN_DIAGNOSTICS','Independent verification incomplete')
    require(score['producer_sha256']==sha(HERE/'run_transfer_diagnostics.py'),'Producer source changed')
    require(independent['verifier_sha256']==sha(HERE/'verify_transfer_diagnostics.py'),'Verifier source changed')
    require(independent['verified_output_pins']==score['outputs'],'Independent receipt binds other outputs')
    require(score['contract_sha256']==sha(HERE/'CONTRACT.json'),'Contract changed')
    for name,pin in score['outputs'].items():
        require(Path(name).name==name and sha(folder/name)==pin,'Verified output changed: '+name)
    return score,independent


def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':13,
        'axes.labelsize':11,'axes.spines.top':False,'axes.spines.right':False,
        'axes.edgecolor':'#B8C1CA','text.color':'#273648','axes.labelcolor':'#273648',
        'xtick.color':'#4E5C6B','ytick.color':'#4E5C6B','pdf.fonttype':42,
        'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white'})


def legend(fig,x=.54,y=.88):
    handles=[Line2D([0],[0],marker='o',linestyle='',color=COLORS[s],markersize=7,label=LABELS[s]) for s in SCENARIOS]
    fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(x,y),ncol=3,frameon=False,fontsize=10)


def save(fig,out,stem,title):
    result=[]
    for ext in ('png','pdf'):
        path=out/(stem+'.'+ext)
        kwargs={'dpi':210,'bbox_inches':'tight','pad_inches':.2}
        if ext=='pdf':kwargs['metadata']={'Title':title,'Author':'BatVerticalDB','CreationDate':None,'ModDate':None}
        fig.savefig(path,**kwargs);result.append(path)
    plt.close(fig)
    return result


def forest_figure(forest,associations,out):
    selected=[r for r in forest if r['mode']==MODE and r['comparison']=='traits_beyond_diet']
    require(len(selected)==33,'Expected 11 forests in each effort scenario')
    fig,ax=plt.subplots(figsize=(11,7.9))
    fig.subplots_adjust(left=.11,right=.97,bottom=.26,top=.78)
    fig.text(.025,.97,'Trait distance and transfer gains',fontsize=20,fontweight='bold',va='top')
    fig.text(.025,.915,'Forests and genera excluded from training · 73 capture pairs · 11 forests',fontsize=12,va='top')
    legend(fig,.54,.865)
    ax.axhline(0,color='#81909E',ls='--',lw=1)
    ax.grid(color='#E8ECF1',lw=.7);ax.set_axisbelow(True)
    for s in SCENARIOS:
        local=sorted((r for r in selected if r['scenario_id']==s),key=lambda r:r['landscape_id'])
        ax.scatter([float(r['novelty_6']) for r in local],[float(r['logscore_gain']) for r in local],
                   s=48 if s=='nominal_6_7' else 32,color=COLORS[s],edgecolors='white',linewidths=.5,zorder=4)
    nominal=sorted((r for r in selected if r['scenario_id']=='nominal_6_7'),key=lambda r:float(r['novelty_6']))
    for i,r in enumerate(nominal):
        label=r['landscape_id'].replace('_',' ')
        dx=-6 if i>=8 else 6
        dy=10 if i%2==0 else -16
        overrides={'Dzibilchaltun':(-8,11),'Guaribas SEMA3':(-14,18),
                   'Madre Selva':(-8,-24),'BDFFP':(8,12)}
        dx,dy=overrides.get(label,(dx,dy))
        ax.annotate(label,(float(r['novelty_6']),float(r['logscore_gain'])),xytext=(dx,dy),
                    textcoords='offset points',ha='right' if dx<0 else 'left',fontsize=9,
                    arrowprops={'arrowstyle':'-','color':'#B8C1CA','lw':.6} if label in overrides else None,
                    bbox={'boxstyle':'round,pad=0.15','fc':'white','ec':'none','alpha':.8})
    ax.margins(x=.14,y=.24)
    ax.set_xlabel('Mean distance to the closest training taxon\nRMS distance in six training-standardized predictors')
    ax.set_ylabel('Mixture log-score gain: TD − D\nPositive values favor all five traits beyond plant diet')
    main=[r for r in associations if r['mode']==MODE and r['comparison']=='traits_beyond_diet' and r['endpoint']=='logscore_gain']
    require(len(main)==3,'Missing primary descriptive associations')
    text=[]
    for s in SCENARIOS:
        r=next(r for r in main if r['scenario_id']==s)
        val=f'{float(r["rho"]):+.3f}' if r['rho'] else 'undefined'
        text.append(f'{LABELS[s]}: Spearman ρ = {val}')
    fig.text(.025,.145,'  |  '.join(text),fontsize=10)
    fig.text(.025,.095,'Each point is one forest mean. Six predictors: four wing/size traits, peak frequency, and plant diet.',fontsize=9.5)
    fig.text(.025,.052,'Descriptive associations in previously exposed data; effort assumptions reuse the same observations.',fontsize=9.5)
    return save(fig,out,'bat_vertical_v16_transfer_domain','Trait distance and transfer gains')


def taxon_figure(groups,out):
    selected=[r for r in groups if r['mode']==MODE and r['grouping']=='taxon']
    pairs=[('traits_beyond_diet','logscore_gain_global_contribution',1,'All traits beyond plant diet\nTD − D','Contribution to overall log-score gain'),
           ('wing_beyond_diet','absolute_error_reduction_global_contribution',100,'Wing/size beyond plant diet\nDW − D','Contribution to overall MAE reduction (pp)')]
    taxon=sorted({r['group_id'] for r in selected})
    require(len(taxon)==19,'Main taxon roster differs')
    mass={r['group_id']:float(r['weight_mass']) for r in selected if r['scenario_id']=='nominal_6_7' and r['comparison']=='traits_beyond_diet'}
    fig,axes=plt.subplots(1,2,figsize=(14.2,10.2),sharey=True)
    fig.subplots_adjust(left=.345,right=.98,bottom=.18,top=.79,wspace=.25)
    fig.text(.025,.98,'Where the transfer gains originate',fontsize=20,fontweight='bold',va='top')
    fig.text(.025,.935,'All 19 evaluated taxon keys retained · original forest weights preserved',fontsize=12,va='top')
    legend(fig,.65,.90)
    y=np.arange(len(taxon))
    for ax,(comparison,column,scale,title,label) in zip(axes,pairs):
        ax.set_title(title,pad=12)
        ax.axvline(0,color='#81909E',ls='--',lw=1)
        ax.grid(axis='x',color='#E8ECF1',lw=.7);ax.set_axisbelow(True)
        for si,s in enumerate(SCENARIOS):
            lookup={r['group_id']:r for r in selected if r['comparison']==comparison and r['scenario_id']==s}
            require(set(lookup)==set(taxon),'Missing taxon comparison')
            ax.scatter([float(lookup[k][column])*scale for k in taxon],y+(si-1)*.16,
                       s=30,color=COLORS[s],edgecolors='white',linewidths=.35,zorder=3)
        ax.set_xlabel(label+'\nPositive contributions improve the full evaluation')
        ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
        ax.margins(x=.14)
    labels=[k.replace('_',' ').capitalize()+f'  ({100*mass[k]:.1f}%)' for k in taxon]
    axes[0].set_yticks(y,labels,fontsize=9.5)
    axes[0].invert_yaxis()
    fig.text(.025,.105,'Percentages are each taxon’s original evaluation weight. Each point is Σ(original row weight × paired gain).',fontsize=10)
    fig.text(.025,.065,'Contributions sum to the overall gain. Taxa are not independent replicates; no within-taxon reweighting is applied.',fontsize=10)
    fig.text(.025,.025,'Left: primary log score for the frozen TD−D reference. Right: secondary MAE for the wing/size increment.',fontsize=10)
    return save(fig,out,'bat_vertical_v16_taxon_contributions','Taxon contributions to transfer gains')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--readback-dir',type=Path,required=True)
    args=parser.parse_args();folder=args.readback_dir
    score,independent=checked(folder)
    out=folder/'figures';out.mkdir(exist_ok=True)
    style()
    output=forest_figure(rows(folder/'forest_contrasts.csv'),rows(folder/'forest_associations.csv'),out)
    output+=taxon_figure(rows(folder/'group_contributions.csv'),out)
    receipt=dict(status='PLOTTED_INDEPENDENTLY_VERIFIED_V16_DIAGNOSTICS',generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        plotter_sha256=sha(__file__),contract_sha256=sha(HERE/'CONTRACT.json'),
        diagnostics_receipt_sha256=sha(folder/'diagnostics_receipt.json'),numerical_readback_sha256=sha(folder/'numerical_readback.json'),
        input_pins={n:sha(folder/n) for n in ['forest_contrasts.csv','forest_associations.csv','group_contributions.csv']},
        outputs={p.name:{'sha256':sha(p),'bytes':p.stat().st_size} for p in output})
    (out/'FIGURE_RECEIPT.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'status':receipt['status'],'figure_files':len(output)}))


if __name__=='__main__':main()
