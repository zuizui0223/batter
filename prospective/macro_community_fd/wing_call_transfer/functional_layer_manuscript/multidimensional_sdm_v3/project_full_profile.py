"""MD3D: project fixed MD1/2 fits, never refit or change old predictions."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from affine import Affine
from rasterio.io import MemoryFile
from netCDF4 import Dataset
from scipy.ndimage import binary_dilation
from scipy.spatial import Delaunay
from scipy.special import expit,softmax,logsumexp
from numpy.polynomial.legendre import leggauss
from pyproj import Transformer
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

inp,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
here=Path(__file__).resolve().parent
base=here.parent/"all_pair_layer_transfer"
R={"status":"START","protocol":"06adda3cecce925c7f5a02b7a28e74170cf99df0","occupancy_gate":False,"vertical_gate":False,"refits":0}
def sha(b):return hashlib.sha256(b).hexdigest()
def fsha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def gitsha(p):
    b=p.read_bytes();return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def need(v,msg):
    if not v:raise ValueError(msg)
def save(status):
    R["status"]=status
    (out/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
    print("MD3D",status,flush=True)
def zipopen(name,digest):
    p=inp/name;need(fsha(p)==digest,"ZIP hash "+name)
    z=zipfile.ZipFile(p);need(z.testzip() is None,"ZIP CRC "+name);return z
def member(z,name,digest=None):
    n=[p for p in z.namelist() if Path(p).name==name];need(len(n)==1,"member "+name)
    b=z.read(n[0]);need(digest is None or sha(b)==digest,"member hash "+name);return b
def npz(z,name,h):
    with np.load(io.BytesIO(member(z,name,h)),allow_pickle=False) as a:return {k:a[k] for k in a.files}
def get(nc,k):return np.ma.filled(nc[k][:],np.nan) if nc[k].dtype.kind=="f" else np.asarray(nc[k][:])
def mx(a,b):return float(np.nanmax(abs(a-b)))
def main():
    with zipopen("v95b.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3") as z:
        E=npz(z,"gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77")
    with zipopen("v83.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7") as z:
        V=npz(z,"native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf")
    with zipopen("md1.zip","00bff88d72c8059ba55b59dacbf88b2a508163822a4f6856900e1a617bc1f516") as z:
        md1=json.loads(member(z,"result.json"))
        (inp/"md1.nc").write_bytes(member(z,"multidimensional_sdm.nc","f90b2908c116e389bb87bdb5541ea332e4415a35199357723a76b5c5fe450dff"))
    with zipopen("md2.zip","3fa0ff5d536587fa9d8359a76b2e4467cb09e561e30fff1128a8271cbaf28fc0") as z:
        coefs=json.loads(member(z,"coefficients.json"))
        (inp/"md2.nc").write_bytes(member(z,"multidimensional_sdm_v2.nc","5150d59f4a2beb890f5dde237309534b235ef88b8cdf7306a24c50af3276f8c2"))
    for k in ("row","col","regions","region"):need(np.array_equal(E[k],V[k]),"aligned E/V "+k)
    need(len(E["row"])==167361 and int(E["epsg"])==6933 and np.array_equal(E["height_edges_m"],np.arange(17)*5),"native dimensions")
    need(E["complete"].all() and E["valid"].all() and (E["count"]>=10).all(),"native measured support")
    D=E["mean_PAVD"].astype(float);a=V["values"].astype(float)
    A=5*D.sum(1);frac=5*D/A[:,None]
    need(np.isfinite(a).all() and (D>=0).all() and (A>0).all() and mx(A,E["integrated_density_index"])<1e-7,"native values")
    clim=a[:,2:8].copy();clim[:,4]=np.log1p(clim[:,4])
    X=np.column_stack([clim[:,0],clim[:,4],clim[:,1:4],clim[:,5],a[:,0],np.log1p(A),a[:,8],a[:,9],frac[:,:7],frac[:,7:].sum(1)])
    need(X.shape==(167361,18) and np.isfinite(X).all(),"features")
    with Dataset(inp/"md2.nc") as nc:
        names=nc["species"][:].tolist();oldmodels=nc["model"][:].tolist()
        oldrc=np.c_[get(nc,"row"),get(nc,"col")]
        oldpar=np.c_[get(nc,"parent_row"),get(nc,"parent_col")]
        oldcommon=get(nc,"common_support").astype(bool)
        oldH=get(nc,"horizontal_score");oldq=get(nc,"conditional_height_allocation")
        oldS=get(nc,"relative_suitability")
        oldflags=get(nc,"vertical_extrapolation").astype(bool)
        trained=get(nc,"vertical_training_taxon")
        oldfd={d:get(nc,d+"_between_fraction") for d in ["skeletal","acoustic"]}
        oldmh=get(nc,"assemblage_mean_height_m")
        oldtrait=get(nc,"trait_FL_PF_AR_D3_D5")
    need(len(names)==29 and oldcommon.shape==(17007,29) and oldcommon.sum()*7==2818011,"old support")
    keep_taxa=oldcommon.any(0)
    need(keep_taxa.sum()==28 and set(np.array(names)[~keep_taxa])=={"pteronotus_parnellii"},"roster")
    with Dataset(inp/"md1.nc") as nc:
        need(nc["species"][:].tolist()==names and np.array_equal(np.c_[get(nc,"row"),get(nc,"col")],oldrc),"MD1 alignment")
        oldcanopy=get(nc,"canopy")
    wdir=base/"wing_convergence"
    fp=wdir/"JDF29_RESULT_20261205.json";ip=wdir/"JDF29_INPUT_20261205.json"
    need(gitsha(fp)=="b55265000636c27c0385b86e3c3805ff57fc660c" and gitsha(ip)=="5de1ad8d9c84116a60469168f30d7e85d203c71d","traits/kernel blobs")
    F=json.loads(fp.read_text());I=json.loads(ip.read_text())
    need(F["full"]["species"]==names,"trait names")
    traits=np.array([F["full"]["scaled"][s] for s in names]);L=np.array(F["full"]["L"])
    K=np.array([[I["K_triangle"][max(i,j)][min(i,j)] for j in range(len(names))] for i in range(len(names))])
    need(mx(L@L.T,K)<1e-10 and mx(traits,oldtrait)<1e-10,"trait and kernel replay")
    ph=inp/"phylacine.zip";need(fsha(ph)=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01","range source")
    masks={};geo=None
    with zipfile.ZipFile(ph) as z:
        need(z.testzip() is None,"range CRC")
        paths={Path(k).stem.lower():k for k in z.namelist() if k.startswith("Data/Ranges/Current/") and k.endswith(".tif")}
        for s in names:
            with MemoryFile(z.read(paths[s])) as mem,mem.open() as ds:
                g=(ds.shape,tuple(ds.transform)[:6],ds.crs.to_epsg())
                if geo is None:geo=g
                need(g==geo and g[2]==6933,"range geometry")
                masks[s]=ds.read(1)==1
    shape,tf,epsg=geo;T=Affine(*tf);t=Affine(*E["transform"])
    rr,cc=E["row"].astype(int),E["col"].astype(int)
    xx,yy=t*(cc+.5,rr+.5);pc,pr=(~T)*(xx,yy);pr=np.floor(pr).astype(int);pc=np.floor(pc).astype(int)
    need(((pr>=0)&(pr<shape[0])&(pc>=0)&(pc<shape[1])).all(),"parent bounds")
    parents,inv,cnt=np.unique(np.c_[pr,pc],axis=0,return_inverse=True,return_counts=True)
    need(len(parents)==5469 and (cnt>=8).sum()==4076,"MD2 parent counts")
    PM=np.column_stack([np.bincount(inv,weights=X[:,j],minlength=len(parents))/cnt for j in range(18)])
    ni={tuple(k):i for i,k in enumerate(zip(rr,cc))}
    oi=np.array([ni[tuple(k)] for k in oldrc])
    need(np.array_equal(np.c_[pr[oi],pc[oi]],oldpar),"old parents")
    # Original canopy is coarse woody-canopy height, not expm1(native RH98).
    bp=base/"bat_layer_sdm.nc";need(gitsha(bp)=="c12bda019154a175907be581927563987136111b","base canopy blob")
    with Dataset(bp) as nc:
        bx,by=get(nc,"x"),get(nc,"y")
        px,py=T*(np.arange(shape[1])+.5,np.full(shape[1],.5))
        _,py=T*(np.full(shape[0],.5),np.arange(shape[0])+.5)
        need(len(bx)==shape[1] and len(by)==shape[0] and mx(bx,px)<.1 and mx(by,py)<.1,"base parent axes")
        canopy=get(nc,"woody_canopy_height")[pr,pc].astype(float)
    need(mx(canopy[oi],oldcanopy)<1e-5 and np.isfinite(canopy[oi]).all(),"old canopy replay")
    # MD1 used decimal-roundtripped atlas canopy. At a training-range boundary,
    # a 5e-11 m representation difference can flip all seven marginal flags.
    # Preserve exact archived canopy for every native cell sharing an old parent;
    # retain original coarse source value for parents with no historical counterpart.
    R["canopy_source_old_max_difference_m"]=mx(canopy[oi],oldcanopy)
    need(R["canopy_source_old_max_difference_m"]<1e-8,"old canopy precision mismatch")
    for parent in np.unique(inv[oi]):
        vv=oldcanopy[inv[oi]==parent]
        need(np.all(vv==vv[0]),"inconsistent old parent canopy")
        canopy[inv==parent]=vv[0]
    need(np.array_equal(canopy[oi],oldcanopy),"canonical archived canopy")
    R["canonical_old_canopy_parents"]=int(len(np.unique(inv[oi])))
    Y=np.column_stack([masks[s][parents[:,0],parents[:,1]] for s in names])
    range_support=Y[inv]&keep_taxa[None,:]
    rich=range_support.sum(1)
    admitted=(cnt[inv]>=8)&np.isfinite(canopy)&(canopy>=0)
    valid=range_support&admitted[:,None]
    cells=valid.sum(1)>=5
    R["support_census"]={"all_native":len(rr),"literal_range_any":int((rich>0).sum()),"literal_range_ge5":int((rich>=5).sum()),
        "range_ge5_parent_ge8":int(((rich>=5)&(cnt[inv]>=8)).sum()),"range_ge5_parent_canopy":int(cells.sum()),
        "species_cells_in_1_to_4_taxon_context":int(valid[~cells].sum()),"old_cells":len(oi)}
    need(cells[oi].all(),"old cells not retained")
    need(np.array_equal(valid[oi],oldcommon),"old species mask mismatch")
    ii=np.flatnonzero(cells);N=len(ii);rev=np.full(len(rr),-1);rev[ii]=np.arange(N);oldi=rev[oi].astype(int)
    common=valid[ii];par=inv[ii];can=canopy[ii];pavd=D[ii,:7]
    old=np.zeros(N,bool);old[oldi]=True
    modeldims={"C2":2,"C6":6,"V":10,"P":18,"P_native":18};models=list(modeldims)
    H=np.full((5,N,len(names)),np.nan);hf=np.zeros((N,len(names)),bool);hn=hf.copy()
    for j,s in enumerate(names):
        if not keep_taxa[j]:continue
        need(s in coefs,"full fit "+s)
        tr=(cnt>=8)&binary_dilation(masks[s],structure=np.ones((3,3),bool),iterations=10)[parents[:,0],parents[:,1]]
        lo=PM[tr].min(0);hi=PM[tr].max(0);w=common[:,j]
        hf[w,j]=np.any((PM[par[w]]<lo)|(PM[par[w]]>hi),axis=1)
        hn[w,j]=np.any((X[ii[w]]<lo)|(X[ii[w]]>hi),axis=1)
        for k,(m,d) in enumerate(modeldims.items()):
            b=coefs[s]["P" if m=="P_native" else m]
            x=(X[ii[w],:d] if m=="P_native" else PM[par[w],:d])
            z=(x-np.array(b["mu"]))/np.array(b["sd"]);z[:,np.array(b["zero"],bool)]=0
            H[k,w,j]=expit(np.c_[np.ones(len(z)),z,z*z]@np.array(b["beta"]))
    need(np.array_equal(np.isfinite(H),np.broadcast_to(common,H.shape)),"H masks")
    # Exact algebraic collapse of MD1 J design columns to scalar polynomial terms.
    b=np.array(md1["coefficients"]["J"]);need(b.shape==(74,),"J coefficients")
    v=traits[:,[0,1,3,4]];lin=b[0]+L@b[2:31]+v@b[60:64];quad=b[1]+L@b[31:60]+v@b[64:68]
    direct_p=b[68]+traits[:,[1,3,4]]@b[70:73]
    p=np.log1p(pavd/.1);p-=p.mean(1,keepdims=True)
    mid=np.arange(7)*5+2.5;nodes,weights=leggauss(3)
    rate=np.empty((N,len(names),7))
    for z in range(7):
        ts=(mid[z]+2.5*nodes-17.5)/10
        eta=(lin[None,:,None]+b[69]*p[:,z,None,None]+b[73]*(can[:,None,None]-25)/10)*ts[None,None,:]+quad[None,:,None]*ts[None,None,:]**2+p[:,z,None,None]*direct_p[None,:,None]
        rate[:,:,z]=logsumexp(eta+np.log(weights/2),axis=2)
    q=softmax(rate,axis=2)
    q=np.where(common[:,:,None],q,np.nan)
    pa=np.array([f["pavd"] for f in md1["source_profiles"].values()]);ca=np.array([f["canopy"] for f in md1["source_profiles"].values()])
    flag=(pavd<pa.min(0))|(pavd>pa.max(0))|(can[:,None]<ca.min())|(can[:,None]>ca.max())
    sites=pd.DataFrame(I["sites"]);prof=(pavd[:,3:5].mean(1)-pavd[:,:2].mean(1))/(pavd[:,3:5].mean(1)+pavd[:,:2].mean(1))
    hull=np.zeros(N,bool);finite=np.isfinite(prof)
    hull[finite]=Delaunay(sites[["canopy","profile"]].values).find_simplex(np.c_[can[finite],prof[finite]],tol=1e-10)>=0
    order=[oldmodels.index(m) for m in models]
    audit={"H_old":mx(H[:,oldi],oldH[order]),"q_old":mx(q[oldi],oldq),"canopy_old":mx(can[oldi],oldcanopy),
           "flags_old_equal":bool(np.array_equal(flag[oldi],oldflags)),"old_hull_inside":int(hull[oldi].sum()),
           "q_closure":float(np.nanmax(abs(q.sum(2)-1))),"S_closure":0.,"S_old":0.,"FD_old":0.,"height_old":0.,"FD_identity":0.,"Rao_check":0.}
    R["audit"]=audit
    audit["old_flag_mismatch_count"]=int(np.count_nonzero(flag[oldi]!=oldflags))
    print("MD3D_REPLAY_DIAGNOSTIC",json.dumps(audit),flush=True)
    need(audit["H_old"]<3e-6 and audit["q_old"]<3e-6 and audit["flags_old_equal"] and hull[oldi].all(),"old prediction/flag replay")
    Q=np.nan_to_num(q,nan=0);Q/=np.where(common,Q.sum(2),1)[:,:,None]
    regions=E["regions"][E["region"][ii]]
    R["support"]={"cells":N,"parents":int(len(np.unique(par))),"new_cells":int((~old).sum()),"species":int(common.any(0).sum()),
        "species_height_values_per_model":int(common.sum()*7),"by_region":{str(k):int((regions==k).sum()) for k in np.unique(regions)},
        "old_or_new_hull_cells":[int((old&hull).sum()),int((~old&hull).sum())],
        "old_or_new_no_vertical_marginal_extrapolation":[int((old&~flag.any(1)).sum()),int((~old&~flag.any(1)).sum())],
        "species_cells_horizontal_parent_extrapolation":int(hf.sum()),"species_cells_native_extrapolation":int(hn.sum()),
        "per_species":{s:{"old_cells":int(oldcommon[:,j].sum()),"new_cells":int(common[~old,j].sum())} for j,s in enumerate(names) if keep_taxa[j]}}
    R["audit"]=audit;save("OLD_REPLAY_PASS")
    ncpath=out/"multidimensional_sdm_full.nc"
    FD={};mean={};layer={}
    with Dataset(ncpath,"w",format="NETCDF4") as nc:
        nc.title="MD3D fixed MD2 horizontal range scores x MD1 conditional relative recorded height allocation"
        nc.interpretation="Not occupancy or abundance. No refitting. New domains flagged for extrapolation."
        for k,n in [("model",5),("cell",N),("species",29),("height",7),("bounds",2),("trait",5)]:nc.createDimension(k,n)
        nc.createVariable("model",str,("model",))[:]=np.array(models,object)
        nc.createVariable("species",str,("species",))[:]=np.array(names,object)
        nc.createVariable("height_m","f8",("height",))[:]=mid
        nc.createVariable("height_bounds_m","f8",("height","bounds"))[:]=np.c_[mid-2.5,mid+2.5]
        for k,arr in [("row",rr[ii]),("col",cc[ii]),("parent_row",pr[ii]),("parent_col",pc[ii]),("n_parent_profile_cells",cnt[par])]:
            nc.createVariable(k,"i4",("cell",))[:]=arr
        lon,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(xx[ii],yy[ii])
        for k,arr in [("lon",lon),("lat",lat),("x",xx[ii]),("y",yy[ii]),("canopy",can)]:
            nc.createVariable(k,"f8",("cell",))[:]=arr
        nc.createVariable("region",str,("cell",))[:]=np.asarray(regions,object)
        nc.createVariable("trait_FL_PF_AR_D3_D5","f8",("species","trait"))[:]=traits
        nc.createVariable("vertical_training_taxon","i1",("species",))[:]=trained
        for k,arr,dims in [("original_atlas",old,("cell",)),("inside_original_hull",hull,("cell",)),
            ("common_support",common,("cell","species")),("vertical_extrapolation",flag,("cell","height")),
            ("horizontal_parent_extrapolation",hf,("cell","species")),("horizontal_native_extrapolation",hn,("cell","species"))]:
            nc.createVariable(k,"i1",dims,zlib=True)[:]=arr
        nc.createVariable("PAVD","f4",("cell","height"),zlib=True)[:]=pavd
        nc.createVariable("conditional_height_allocation","f4",("cell","species","height"),fill_value=np.nan,zlib=True)[:]=q
        hv=nc.createVariable("horizontal_score","f4",("model","cell","species"),fill_value=np.nan,zlib=True)
        sv=nc.createVariable("relative_suitability","f4",("model","cell","species","height"),fill_value=np.nan,zlib=True,complevel=4,chunksizes=(1,min(N,512),29,7))
        mv=nc.createVariable("assemblage_mean_height_m","f4",("model","cell"),zlib=True)
        lv=nc.createVariable("layer_share","f4",("model","cell","height"),zlib=True)
        fv={d:nc.createVariable(d+"_between_fraction","f4",("model","cell"),zlib=True) for d in ["skeletal","acoustic"]}
        wv={d:nc.createVariable(d+"_within_variance","f4",("model","cell","height"),zlib=True) for d in fv}
        for k,m in enumerate(models):
            h=H[k];S=h[:,:,None]*q;hv[k]=h;sv[k]=S
            audit["S_closure"]=max(audit["S_closure"],float(np.nanmax(abs(S.sum(2)-h))))
            audit["S_old"]=max(audit["S_old"],mx(S[oldi],oldS[order[k]]))
            U=np.nan_to_num(h,nan=0);U/=U.sum(1,keepdims=True);W=U[:,:,None]*Q;wt=W.sum(1);P=W/wt[:,None,:]
            mh=wt@mid;mv[k]=mh;lv[k]=wt;mean[m]=mh;layer[m]=wt
            audit["height_old"]=max(audit["height_old"],mx(mh[oldi],oldmh[order[k]]))
            FD[m]={}
            for d,tr in [("skeletal",traits[:,3:5]),("acoustic",traits[:,1:2])]:
                mu=U@tr;total=(U*np.sum((tr[None,:,:]-mu[:,None,:])**2,axis=2)).sum(1)
                mus=np.einsum("nsz,sd->nzd",P,tr)
                within=np.einsum("nsz,nsz->nz",P,np.sum((tr[None,:,None,:]-mus[:,None,:,:])**2,axis=3))
                between=np.sum(wt*np.sum((mus-mu[:,None,:])**2,axis=2),axis=1)
                need((total>1e-12).all(),"FD denominator")
                frac=between/total;fv[d][k]=frac;wv[d][k]=within;FD[m][d]=frac
                audit["FD_identity"]=max(audit["FD_identity"],float(abs(total-(wt*within).sum(1)-between).max()))
                audit["FD_old"]=max(audit["FD_old"],mx(frac[oldi],oldfd[d][order[k]]))
                DD=((tr[:,None,:]-tr[None,:,:])**2).sum(2)
                for j in np.linspace(0,N-1,min(N,53),dtype=int):
                    g=U[j]@DD@U[j];al=np.array([P[j,:,z]@DD@P[j,:,z] for z in range(7)])
                    audit["Rao_check"]=max(audit["Rao_check"],abs(frac[j]-(1-wt[j]@al/g)))
            print("MAP",m,flush=True)
    def pe(v,mask):
        if not mask.any():return None
        _,inv,n=np.unique(par[mask],return_inverse=True,return_counts=True)
        return float(np.mean(np.bincount(inv,weights=np.asarray(v)[mask])/n))
    def qtiles(x):return np.quantile(x,[0,.1,.5,.9,1]).tolist()
    groups={"all":np.ones(N,bool),"old":old,"new":~old,"new_inside_hull":~old&hull,"new_no_vertical_marginal_extrapolation":~old&~flag.any(1)}
    R["groups"]={}
    for g,sel in groups.items():
        if not sel.any():continue
        R["groups"][g]={"cells":int(sel.sum()),"parents":int(len(np.unique(par[sel]))),"models":{m:{
            "mean_height_parent_equal":pe(mean[m],sel),"height_quantiles":qtiles(mean[m][sel]),
            "fd_parent_equal_pct":{d:100*pe(FD[m][d],sel) for d in FD[m]},
            "fd_pct_quantiles":{d:qtiles(100*FD[m][d][sel]) for d in FD[m]}} for m in models},
            "V_minus_C6_fd_mean_abs_pp":{d:100*pe(abs(FD["V"][d]-FD["C6"][d]),sel) for d in FD["V"]},
            "P_minus_V_fd_mean_abs_pp":{d:100*pe(abs(FD["P"][d]-FD["V"][d]),sel) for d in FD["V"]}}
    with Dataset(ncpath) as nc:
        qq=get(nc,"conditional_height_allocation")
        audit["readback_q"]=mx(qq,q)
        audit["readback_H"]=0.;audit["readback_S"]=0.
        need(np.array_equal(np.isfinite(qq).all(2),common),"readback support")
        for k in range(5):
            hh=np.ma.filled(nc["horizontal_score"][k],np.nan);ss=np.ma.filled(nc["relative_suitability"][k],np.nan)
            need(np.array_equal(np.isfinite(hh),common) and np.array_equal(np.isfinite(ss).all(2),common),"readback H/S support")
            audit["readback_H"]=max(audit["readback_H"],mx(hh,H[k]))
            audit["readback_S"]=max(audit["readback_S"],mx(ss.sum(2),hh))
    for k,v in audit.items():
        if k in ("flags_old_equal","old_hull_inside","old_flag_mismatch_count"):continue
        # Height in meters, float32 readback can exceed 1e-6.
        need(v<(1e-5 if k in ("height_old","canopy_old") else 3e-6),"numerical check "+k)
    df=pd.DataFrame({"row":rr[ii],"col":cc[ii],"lat":lat,"lon":lon,"parent_row":pr[ii],"parent_col":pc[ii],"region":regions,
        "old_atlas":old,"inside_original_hull":hull,"vertical_extrapolated_bands":flag.sum(1),"n_species":common.sum(1),
        **{m+"_height_m":mean[m] for m in models},**{m+"_"+d+"_between_pct":100*FD[m][d] for m in models for d in FD[m]}})
    df.to_csv(out/"cell_summary.csv.gz",index=False)
    fig,axs=plt.subplots(2,2,figsize=(11,9),constrained_layout=True)
    for ax,v,title in zip(axs.flat,[old.astype(float),flag.sum(1),100*FD["V"]["skeletal"],100*FD["V"]["acoustic"]],["Original atlas (1) / extension (0)","Vertical extrapolation: number of bands","V skeletal between-height FD (%)","V acoustic between-height FD (%)"]):
        s=ax.scatter(lon,lat,c=v,s=2,linewidths=0);ax.set_title(title);ax.set_aspect("equal");fig.colorbar(s,ax=ax,shrink=.7)
    fig.savefig(out/"full_domain_maps.png",dpi=170);plt.close(fig)
    R["netcdf_sha256"]=fsha(ncpath);save("FULL_PROFILE_PROJECTION_COMPLETE")
try:main()
except Exception as e:
    R["error"]=str(e);save("EXECUTION_STOP");raise
