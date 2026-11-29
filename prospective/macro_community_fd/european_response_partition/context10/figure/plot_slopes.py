"""Draw the two 10-species vectors and pointwise spatial block uncertainty."""
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent/'inputs'


def main():
    points = pd.read_csv(INPUT/'points.csv').sort_values('species').set_index('species')
    columns = points.index.to_list()
    assert len(columns) == 10 and points.loc['Nyctalus leisleri','north_providers']==1
    styles = [
        ('europe', 'European discovery region', '#287287', 'o', -.145),
        ('north', 'Northern holdout region', '#A45225', 'D', .145),
    ]
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.unicode_minus':True})
    fig = plt.figure(figsize=(8.4,6.7), facecolor='white')
    layout = fig.add_gridspec(1,2,width_ratios=[11.5,1.7],wspace=.06,
                             left=.31,right=.98,bottom=.22,top=.78)
    ax = fig.add_subplot(layout[0,0])
    support = fig.add_subplot(layout[0,1],sharey=ax)
    y = np.arange(len(columns))
    ax.axvline(0., color='#55636A', lw=1.15, zorder=1)
    for k in [-.2,-.1,.1,.2]:
        ax.axvline(k,color='#DBE2E5',lw=.65,zorder=0)
    for row in range(1,len(y),2):
        for pane in [ax,support]:
            pane.axhspan(row-.5,row+.5,color='#F5F7F8',lw=0,zorder=-1)

    handles = []
    for region,label,color,marker,offset in styles:
        data = pd.read_csv(INPUT/f'{region}_block_draws.csv').set_index('draw')[columns].dropna()
        assert len(data)=={'europe':999,'north':933}[region]
        lo,hi = data.quantile([.025,.975]).to_numpy()
        pos = y+offset
        ax.hlines(pos,lo,hi,color=color,lw=1.9,zorder=2)
        ax.scatter(points[region],pos,s=38,marker=marker,color=color,edgecolor='white',lw=.65,zorder=3)
        handles.append(Line2D([],[],color=color,marker=marker,lw=1.8,markersize=6,label=label))

    ax.set_xlim(-.245,.202)
    ax.set_ylim(len(y)-.55,-.55)
    ax.set_xticks([-.2,-.1,0,.1,.2],labels=['−0.2','−0.1','0','+0.1','+0.2'])
    ax.set_yticks(y,columns)
    ax.tick_params(axis='y',pad=10,length=0,labelsize=10.4)
    ax.tick_params(axis='x',length=3,color='#879195',labelsize=10)
    for item in ax.get_yticklabels():
        item.set_fontstyle('italic')
    ax.spines[['top','left','right']].set_visible(False)
    ax.spines['bottom'].set_color('#8A989D')
    ax.set_xlabel('Relative log-odds change per 0.1 increase in R50',labelpad=9,fontsize=10.4)
    support.set_xlim(0,1)
    support.set_axis_off()
    support.text(.49,1.015,'Northern\nproviders',ha='center',va='bottom',
                 transform=support.transAxes,fontsize=9.2,color='#46585D',linespacing=1.05)
    for j, (s,row) in enumerate(points.iterrows()):
        count = int(row['north_providers'])
        support.text(.49,j,f'{count}†' if count==1 else str(count),va='center',ha='center',
                     fontweight='bold' if count==1 else 'normal',color='#3D474D',fontsize=10)
    fig.text(.035,.95,'Bat responses to forest structure across two regions',
             color='#18333F',fontsize=17,fontweight='bold',ha='left',va='top')
    fig.text(.035,.894,'Each slope is relative to the ten-species mean within its region.',
             fontsize=11,color='#43565C',ha='left',va='top')
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.025,.857),frameon=False,ncol=2,
               borderaxespad=0,handlelength=2.1,columnspacing=1.7,fontsize=10)
    fig.text(.035,.102,'Points are fitted slopes. Bars span pointwise 95% spatial-block bootstrap percentiles,',
             va='top',ha='left',color='#3D4B50',fontsize=9.2)
    fig.text(.035,.076,'using complete rosters (discovery 999/999 draws, north 933/999).',
             va='top',ha='left',color='#3D4B50',fontsize=9.2)
    fig.text(.035,.044,'† Northern N. leisleri records in this network came from one provider across three blocks.',
             va='top',ha='left',color='#3D4B50',fontsize=9.2)
    fig.savefig(HERE/'regional_R50_slopes.png',dpi=260,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    main()
