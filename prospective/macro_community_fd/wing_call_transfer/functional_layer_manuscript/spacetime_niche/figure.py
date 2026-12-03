"""Show the horizontal, vertical, and within-night dimensions of the conditional prediction."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from netCDF4 import Dataset
import numpy as np

HERE=Path(__file__).resolve().parent


def main():
    with Dataset(HERE/"conditional_height_time.nc") as nc:
        fig,axes=plt.subplots(2,2,figsize=(8.7,6.8),layout="constrained",
                              gridspec_kw={"width_ratios":[1.35,1.]})
        im=hm=None
        for row,(key,label) in enumerate([("hypsignathus","Republic of Congo"),("phyllostomus_2023","Panama")]):
            g=nc[key]
            p=g["height_probability"][:]
            z=g["height"][:]
            expected=(p*z[None,:,None,None]).sum(1)
            diff=expected[2]-expected[0]
            x,y=g["x"][:]/1000,g["y"][:]/1000
            ax,bx=axes[row]
            im=ax.imshow(diff,origin="lower",cmap="RdBu_r",norm=TwoSlopeNorm(vcenter=0,vmin=-15,vmax=15),
                         extent=[-.5,x[-1]-x[0]+.5,-.5,y[-1]-y[0]+.5],interpolation="nearest")
            ax.set(title=label,xlabel="East from grid origin (km)",ylabel="North (km)")
            share=p.mean(axis=(-1,-2)).T
            hm=bx.imshow(share,origin="lower",vmin=0,vmax=.5,aspect="auto",cmap="viridis",
                         extent=[-.5,2.5,0,60],interpolation="nearest")
            bx.set(xticks=[0,1,2],xticklabels=["0–4","4–8","8–dawn"],xlabel="Hours after sunset",
                   ylabel="Height band (m)",title="Height distribution across mapped cells")
        fig.colorbar(im,ax=axes[:,0],orientation="horizontal",shrink=.9,label="Predicted mean height, late minus early night (m)")
        fig.colorbar(hm,ax=axes[:,1],orientation="horizontal",shrink=.9,label="Predicted fraction per 10 m band")
        fig.savefig(HERE/"conditional_night.png",dpi=165)
        plt.close(fig)


if __name__=="__main__":
    main()
