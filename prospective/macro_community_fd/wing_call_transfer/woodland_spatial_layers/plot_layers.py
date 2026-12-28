"""Draw the same three projected layers on a single activity scale."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm
from matplotlib.ticker import ScalarFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
data = pd.read_csv(HERE / "tile_predictions.csv").query("scientificName == 'Pipistrellus pipistrellus'")
cols = ["lower_cv_index", "upper_europe_scenario", "upper_amana_traits_scenario"]
values = data[cols].to_numpy()
norm = LogNorm(vmin=np.floor(values.min()), vmax=np.ceil(values.max()))
rects = [[(r.west,r.south),(r.east,r.south),(r.east,r.north),(r.west,r.north)] for r in data.itertuples()]
fig, axes = plt.subplots(1,3,figsize=(10.6,5.4))
fig.subplots_adjust(left=.045,right=.91,top=.76,bottom=.19,wspace=.04)
fig.text(.045,.94,"How high is common pipistrelle activity in the forest canopy?",fontsize=17,weight="bold")
fig.text(.045,.867,"The same English woodland locations, with two ways of projecting activity above the lower detector.",fontsize=10.2)
titles = ["Lower layer  ·  ~2 m", "Canopy  ·  European ratios", "Canopy  ·  Amazon trait model"]
for ax, title, col in zip(axes,titles,cols):
    pc = PolyCollection(rects,array=data[col].to_numpy(),cmap="viridis",norm=norm,edgecolors="none")
    ax.add_collection(pc)
    ax.autoscale()
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.set_title(title,fontsize=10.8,pad=10)
cax=fig.add_axes([.923,.26,.014,.39])
cb=fig.colorbar(pc,cax=cax)
ticks=[x for x in [1,2,3,5,10,20,30,50,100] if norm.vmin <= x <= norm.vmax]
cb.set_ticks(ticks)
cb.ax.yaxis.set_major_formatter(ScalarFormatter())
cb.ax.minorticks_off()
cb.ax.tick_params(labelsize=8)
fig.text(.045,.108,"Each polygon is a generalized survey tile. Colour is an acoustic activity index on a common logarithmic scale.",fontsize=9)
fig.text(.045,.065,"Lower values are spatial holdouts. Canopy values apply a constant species ratio. Unshaded areas have no prediction.",fontsize=9)
fig.text(.045,.018,"Ground data: Forestry Commission & Bat Conservation Trust, NWBS 2021–24 (OGL).",fontsize=8,color="#4e5558")
fig.savefig(HERE/"woodland_layers.png",dpi=170,facecolor="white")
plt.close(fig)
