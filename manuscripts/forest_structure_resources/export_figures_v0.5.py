"""Publication-oriented redraw of fixed v0.4 figure input; no fitting."""
import base64, hashlib, json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pymupdf
from PIL import Image
import io

HERE=Path(__file__).resolve().parent
OUT=HERE/"publication_figures_v0.5";OUT.mkdir(exist_ok=True)
RAW=(HERE/"figure_inputs_v0.4.json").read_bytes()
d=json.loads(RAW)
# Original fixed input: map component estimates have only source-reported
# precision. Use one decimal in the labels, not the extra stored digits.
blue="#356B9B";teal="#138078";ochre="#D09A3E";grey="#A5AEB5";ink="#22333C"
colors=[teal,blue,grey,ochre]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.titlesize":9,
    "axes.labelsize":8,"xtick.labelsize":7.5,"ytick.labelsize":7.5,"legend.fontsize":7.2,
    "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.65,
    "pdf.fonttype":42,"ps.fonttype":42,"svg.fonttype":"none","savefig.facecolor":"white",
    "text.color":ink,"axes.labelcolor":ink,"xtick.color":ink,"ytick.color":ink})
W=180/25.4
records=[]
def title(ax,letter,t):
    ax.set_title(letter+"  "+t,loc="left",fontweight="bold",pad=7)
def grid(ax,axis="y"):
    ax.set_axisbelow(True);ax.grid(axis=axis,color="#DFE5E8",lw=.6)
def save(fig,name):
    # Full-width SVG/PDF plus RGB 600 dpi TIFF. Review from the PDF,
    # not from a separately authored picture.
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    bad=[]
    for ax in fig.axes:
        for item in [ax.title,ax._left_title,ax.xaxis.label,ax.yaxis.label]+list(ax.get_xticklabels())+list(ax.get_yticklabels())+list(ax.texts):
            if item.get_visible() and item.get_text():
                z=item.get_window_extent(renderer)
                if z.x0 < -2 or z.y0 < -2 or z.x1 > fig.bbox.width+2 or z.y1 > fig.bbox.height+2:
                    bad.append(item.get_text())
    if bad:raise RuntimeError(name+" outside figure: "+str(bad))
    for ext in ["pdf","svg","png"]:
        fig.savefig(OUT/f"{name}.{ext}",dpi=600)
    with Image.open(OUT/f"{name}.png") as im:
        im.convert("RGB").save(OUT/f"{name}.tif",compression="tiff_lzw",dpi=(600,600))
        pixels=im.size
    doc=pymupdf.open(OUT/f"{name}.pdf")
    assert len(doc)==1
    page=doc[0];width_mm=page.rect.width/72*25.4
    assert abs(width_mm-180)<.05,(name,width_mm)
    # Ensure extractable text, actual nonblank raster and no replacement chars.
    t=page.get_text()
    assert len(t)>100 and "\ufffd" not in t # check extractability
    pix=page.get_pixmap(matrix=pymupdf.Matrix(1.8,1.8),alpha=False)
    im=Image.frombytes("RGB",(pix.width,pix.height),pix.samples)
    arr=np.asarray(im);assert np.mean(np.any(arr<245,axis=2))>.02
    im.thumbnail((1000,900))
    buf=io.BytesIO();im.save(buf,format="JPEG",quality=84,optimize=True)
    (OUT/f"{name}_review.jpg").write_bytes(buf.getvalue())
    # The review JPEGs are small and returned through logged chunks for
    # direct inspection; no private/raw biological data in this export.
    encoded=base64.b64encode(buf.getvalue()).decode()
    for i in range(0,len(encoded),2400):
        print("FIGREVIEW",name,i//2400,encoded[i:i+2400],flush=True)
    record={"name":name,"width_mm":width_mm,"height_mm":page.rect.height/72*25.4,
            "pixel_dimensions":pixels,"dpi":600,"pdf_text_chars":len(t),
            "pdf_font_sizes":sorted({round(s["size"],2) for b in page.get_text("dict")["blocks"] if "lines" in b for l in b["lines"] for s in l["spans"]}),
            "text_bounds_pass":True,"files":{ext:{"sha256":hashlib.sha256((OUT/f"{name}.{ext}").read_bytes()).hexdigest(),"bytes":(OUT/f"{name}.{ext}").stat().st_size} for ext in ["pdf","svg","png","tif"]}}
    records.append(record);plt.close(fig);doc.close()

fig,ax=plt.subplots(2,2,figsize=(W,5.35),layout="constrained")
for i,(k,letter,head,ref,refname) in enumerate([("broad","A","Held-family flight-space labels",d["broad"]["prevalence"],"Training prevalence"),("within","B","Within-family orientation",d["within"]["uniform"],"Uniform orientation")]):
    a=ax[0,i];z=d[k]
    a.plot(z["width"],z["baseline"],"o-",color=blue,label="Size + phylogeny",lw=1.35,ms=4)
    a.plot(z["width"],z["digit"],"o-",color=teal,label="+ both digit axes",lw=1.35,ms=4)
    a.axhline(ref,c="#7D858A",ls="--",lw=.9,label=refname)
    a.set_xticks(z["width"]);a.set_ylim(.35,.83);a.set_yticks([.4,.5,.6,.7,.8]);a.set_xlabel("Fixed latent SD");a.set_ylabel("Cross-entropy loss")
    title(a,letter,head);grid(a);a.legend(frameon=False,loc="best",fontsize=7)
    a.text(.02,.02,"61 species; 12 families" if i==0 else "54 pairs; 3 mixed families",transform=a.transAxes,fontsize=7,color="#5B6970")
a=ax[1,0];title(a,"C","Latent allocation heterogeneity")
for i,row in enumerate(d["variance"]):
    s=0
    for j,v in enumerate(row["values"]):
        a.barh(i,v,left=s,height=.43,color=colors[j],edgecolor="white",linewidth=.5)
        if v>=8:a.text(s+v/2,i,f"{v:.1f}",ha="center",va="center",fontsize=7.3,color="white" if j in (0,1) else ink)
        s+=v
a.set_yticks([0,1],["Capture (89 spp.)","Acoustic (44 spp.)"]);a.invert_yaxis();a.set_xlim(0,100);a.set_xlabel("Estimated latent variance (%)")
from matplotlib.patches import Patch
a.legend(handles=[Patch(facecolor=c,label=n) for c,n in zip(colors,["Phylogeny","Species","Forest","Species × forest"])],ncol=2,loc="lower left",bbox_to_anchor=(0,-.46),frameon=False)
a=ax[1,1];title(a,"D","Forest-held allocation")
for i,row in enumerate(d["transfer"]):
    a.plot([row["common"],row["phy"]],[i,i],color="#CBD5D9",lw=1.5,zorder=1)
    a.scatter(row["common"],i,s=26,c=grey,label="Common" if i==0 else None,zorder=2)
    a.scatter(row["phy"],i,s=29,c=teal,marker="D",label="Phylogeny" if i==0 else None,zorder=3)
a.set_yticks(range(3),["Capture: one","Acoustic: one","Capture: five"]);a.invert_yaxis();a.set_xlim(.55,.735);a.set_xticks([.55,.60,.65,.70]);a.set_xlabel("Cross-entropy loss");grid(a,"x");a.legend(frameon=False,loc="lower left",bbox_to_anchor=(0,-.36),ncol=2)
save(fig,"fig3_functional_vertical")

fig=plt.figure(figsize=(W,5.65),layout="constrained");gs=fig.add_gridspec(2,2,height_ratios=[1.1,1])
a=fig.add_subplot(gs[0,:]);title(a,"A","Forest differences exceed conditioned references")
labs=[];yy=[]
for k,row in enumerate(d["nullDifference"]):
    y=np.arange(3)+4*k
    mean=np.array(row["mean"]);lo=np.array(row["lo"]);hi=np.array(row["hi"])
    a.errorbar(mean,y,xerr=np.vstack([mean-lo,hi-mean]),fmt="o",c=blue,capsize=2.5,ms=4,lw=1.1)
    a.plot([row["observed"]]*2,[y[0]-.35,y[-1]+.35],ls="--",c=teal,lw=1.3)
    a.text(row["observed"]+.003,y[1],f"Obs. {row['observed']:.3f}",color=teal,va="center",fontsize=8)
    yy.extend(y);labs.extend([f"Min {row['min']}, binomial","Dispersion 0.05","Dispersion 0.15"])
a.set_yticks(yy,labs);a.invert_yaxis();a.set_xlim(.035,.237);a.set_xticks([.05,.10,.15,.20]);a.set_xlabel("Mean absolute between-forest TV difference");grid(a,"x")
a=fig.add_subplot(gs[1,0]);title(a,"B","Cancellation does not imply stability")
x=np.arange(5);w=.24
for j,(key,col,label) in enumerate([("obs",teal,"Observed"),("binomial",grey,"Binomial"),("over",blue,"Dispersion 0.15")]):
    a.bar(x+(j-1)*w,d["cancellation"][key],w,color=col,label=label)
a.set_xticks(x,["Species\nTV","Phylo.","Wing","Call","Diet"]);a.set_ylim(0,.85);a.set_yticks([0,.2,.4,.6,.8]);a.set_ylabel("Cancellation fraction");grid(a);a.legend(frameon=False,loc="upper left",bbox_to_anchor=(0,-.22),ncol=2)
a=fig.add_subplot(gs[1,1]);title(a,"C","Species TV change components")
x=np.arange(2)
for j,(key,col) in enumerate([("obs",teal),("binomial",grey),("over",blue)]):a.bar(x+(j-1)*w,d["components"][key],w,color=col)
a.set_xticks(x,["Membership","Shared\nallocation"]);a.set_ylim(0,.235);a.set_yticks([0,.05,.1,.15,.2]);a.set_ylabel("Mean absolute contribution");grid(a)
save(fig,"fig4_context_null")

fig=plt.figure(figsize=(W,5.9),layout="constrained");gs=fig.add_gridspec(2,2,height_ratios=[.9,1.2])
a=fig.add_subplot(gs[0,:]);title(a,"A","Canopy association across allocation scenarios")
z=np.array(d["mapCorr"]["values"]);im=a.imshow(z,vmin=-1,vmax=1,cmap="RdBu_r",aspect="auto")
a.set_xticks(range(4),d["mapCorr"]["models"]);a.set_yticks(range(5),["Species TV","Phylogenetic","Wing","Acoustic trait","Diet"])
for i in range(5):
    for j in range(4):
        a.text(j,i,f"{z[i,j]:+.3f}",ha="center",va="center",fontsize=8,color="white" if abs(z[i,j])>.63 else ink)
fig.colorbar(im,ax=a,label="Spearman correlation",shrink=.87,pad=.025)
a=fig.add_subplot(gs[1,0]);title(a,"B","Adjacent-cell change components")
for i,row in enumerate(d["mapShares"]["values"]):
    s=0
    for j,v in enumerate(row):
        a.barh(i,v,left=s,height=.54,color=[teal,blue,ochre][j],edgecolor="white",linewidth=.4)
        if v>=9:a.text(s+v/2,i,f"{v:.0f}%",ha="center",va="center",color="white" if j!=2 else ink,fontsize=7)
        s+=v
a.set_yticks(range(5),["Species TV","Phylogenetic","Wing","Acoustic trait","Diet"]);a.invert_yaxis();a.set_xlim(0,100);a.set_xlabel("Absolute component share (%)")
a.legend(handles=[Patch(facecolor=c,label=n) for c,n in zip([teal,blue,ochre],["Membership","Horizontal","Allocation"])],ncol=2,loc="lower left",bbox_to_anchor=(0,-.35),frameon=False)
a=fig.add_subplot(gs[1,1]);title(a,"C","Held-community references")
y=np.arange(len(d["downstream"]["names"]));a.barh(y-.18,d["downstream"]["one"],.33,color=blue,label="One forest")
a.barh(y+.18,d["downstream"]["block"],.33,color=teal,label="Five jointly")
a.set_yticks(y,["Zero","Training mean","Raw canopy","Binomial null","Binomial canopy","Overdisp. null","Overdisp. canopy"])
a.invert_yaxis();a.set_xlim(0,.50);a.set_xlabel("Species TV MAE");grid(a,"x")
a.legend(frameon=False,loc="lower left",bbox_to_anchor=(0,-.35),ncol=2)
save(fig,"figS5_atlas_support")
report={"status":"COMPLETE_EXPORT","input_sha256":hashlib.sha256(RAW).hexdigest(),"figures":records,"width_mm":180,"new_fits":0,"note":"Journal-neutral provisional double-column width. Figure review JPEGs rendered directly from exported PDFs; visual review separately recorded."}
(OUT/"EXPORT_AUDIT.json").write_text(json.dumps(report,indent=2)+"\n")
print("EXPORT_AUDIT",json.dumps(report),flush=True)
