"""Independent synthetic-only algebra check for EXT13; no research files read."""
from pathlib import Path
import itertools
import json
import numpy as np


def run():
    rng=np.random.default_rng(13062026)
    n=6
    families=np.array(["F0","F0","F0","F1","F1","F2"])
    genera=np.array(["G0","G0","G1","G2","G2","G3"])
    pairs=list(itertools.combinations(range(n),2))
    classes=np.array(["BF" if families[i]!=families[j] else "BG" if genera[i]!=genera[j] else "WG" for i,j in pairs])
    assert set(classes)=={"BF","BG","WG"}
    observed=rng.normal(size=(n,2))
    observed_pair=np.array([np.square(observed[i]-observed[j]).sum() for i,j in pairs])
    components={};modelpairs={};means={}
    for r in range(2):
        for model in ["TAX","PHY"]:
            mean=observed+rng.normal(scale=.2+.25*r+.15*(model=="TAX"),size=(n,2))
            means[r,model]=mean
            loading=rng.normal(size=(n,3))
            c=loading@loading.T*.03+np.eye(n)*(.1+.05*(model=="TAX"))
            trace_s=.5+.2*r+.3*(model=="TAX")
            md=np.array([np.square(mean[i]-mean[j]).sum() for i,j in pairs])
            cd=np.array([trace_s*(c[i,i]+c[j,j]-2*c[i,j]) for i,j in pairs])
            components[r,model]=np.column_stack([md,cd])
            modelpairs[r,model]=md+cd
    rosters=[[[0,1,3],[0,1,2,5],[0,2,3,4],[1,2,4],[0,1,2,3,4,5]],
             [[0,1,4,5],[0,2,4],[1,2,3],[0,1,2,4],[0,1,2,3,4,5]]]
    blocks=[[0,0,1,1,1],[0,1,1,1,2]]
    cells=[]
    for r in range(2):
        for ci,sp in enumerate(rosters[r]):
            k=len(sp);mask=np.array([i in sp and j in sp for i,j in pairs])
            coeff=2*mask/k**2
            block=blocks[r][ci]
            weight=1/2/len(set(blocks[r]))/blocks[r].count(block)
            point_weights=np.zeros(n);point_weights[sp]=1/k
            qobs=float(coeff@observed_pair)
            q={model:float(coeff@modelpairs[r,model]) for model in ["TAX","PHY"]}
            factor=q["TAX"]+q["PHY"]-2*qobs
            delta=components[r,"TAX"]-components[r,"PHY"]
            gain6=[];classloss={model:[] for model in ["TAX","PHY"]}
            for cl in ["BF","BG","WG"]:
                cm=classes==cl
                for channel in [0,1]:gain6.append(float((coeff[cm]@delta[cm,channel])*factor))
                for model in classloss:
                    classerror=float(coeff[cm]@(modelpairs[r,model][cm]-observed_pair[cm]))
                    classloss[model].append(classerror*(q[model]-qobs))
            point_mse={};centroid_mse={};centered_mse={}
            for model in ["TAX","PHY"]:
                e=means[r,model]-observed;ebar=point_weights@e
                point_mse[model]=float(point_weights@np.square(e).sum(axis=1)/2)
                centroid_mse[model]=float(ebar@ebar/2)
                centered_mse[model]=float(point_weights@np.square(e-ebar).sum(axis=1)/2)
            cells.append({"region":r,"block":block,"weight":weight,"coeff":coeff,"factor":factor,
                "point_weights":point_weights,"point_mse":point_mse,"centroid_mse":centroid_mse,"centered_mse":centered_mse,
                "qobs":qobs,"q":q,"gain":(q["TAX"]-qobs)**2-(q["PHY"]-qobs)**2,
                "gain6":gain6,"classloss":classloss})
    errors={}
    def close(name,a,b):
        err=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
        assert err < 2e-12,(name,err)
        errors[name]=err
    close("all_cell_six_component_gain_closure",[sum(c["gain6"]) for c in cells],[c["gain"] for c in cells])
    for model in ["TAX","PHY"]:
        close(model+"_all_cell_class_loss_closure",[sum(c["classloss"][model]) for c in cells],[(c["q"][model]-c["qobs"])**2 for c in cells])
        close(model+"_cell_point_centroid_centered_identity",[c["point_mse"][model] for c in cells],[c["centroid_mse"][model]+c["centered_mse"][model] for c in cells])
        u={r:sum(c["weight"]*c["point_weights"] for c in cells if c["region"]==r) for r in range(2)}
        byspecies=sum(u[r]@np.square(means[r,model]-observed).sum(axis=1)/2 for r in range(2))
        bycell=sum(c["weight"]*c["point_mse"][model] for c in cells)
        close(model+"_cell_induced_species_weight_identity",byspecies,bycell)
    # Independent hierarchy implementation, not reusing the scalar cell weights.
    hierarchical=np.mean([np.mean([np.mean([c["gain"] for c in cells if c["region"]==r and c["block"]==b]) for b in sorted(set(blocks[r]))]) for r in range(2)])
    weighted=sum(c["weight"]*c["gain"] for c in cells)
    close("cell_weights_reproduce_block_then_region_means",weighted,hierarchical)
    pairgain_by_region={};pair6_by_region={};acoef={}
    for r in range(2):
        a=sum(c["weight"]*c["factor"]*c["coeff"] for c in cells if c["region"]==r)
        acoef[r]=a
        delta=components[r,"TAX"]-components[r,"PHY"]
        pairgain_by_region[r]=a*(delta[:,0]+delta[:,1])
        six=np.zeros((len(pairs),6))
        for clnum,cl in enumerate(["BF","BG","WG"]):
            for channel in [0,1]:six[classes==cl,clnum*2+channel]=a[classes==cl]*delta[classes==cl,channel]
        pair6_by_region[r]=six
        close("region_"+str(r)+"_pair_gain_closure",pairgain_by_region[r].sum(),sum(c["weight"]*c["gain"] for c in cells if c["region"]==r))
    pairgain=sum(pairgain_by_region.values());pair6=sum(pair6_by_region.values())
    close("global_pair_gain_closure",pairgain.sum(),weighted)
    close("global_pair_component_closure",pair6.sum(axis=0),sum(c["weight"]*np.array(c["gain6"]) for c in cells))
    speciesgain=np.zeros(n)
    for (i,j),value in zip(pairs,pairgain):speciesgain[i]+=value/2;speciesgain[j]+=value/2
    close("species_endpoint_half_allocation",speciesgain.sum(),weighted)
    # Two tempting but incorrect identities are shown not to be valid in general.
    globally_pooled_a=sum(acoef.values())
    mean_delta=np.mean([modelpairs[r,"TAX"]-modelpairs[r,"PHY"] for r in range(2)],axis=0)
    incorrectly_pooled=float(globally_pooled_a@mean_delta)
    classloss_difference=np.array([np.array(c["classloss"]["TAX"])-np.array(c["classloss"]["PHY"]) for c in cells])
    delta_gain_classes=np.array([np.array(c["gain6"]).reshape(3,2).sum(axis=1) for c in cells])
    class_discrepancy=float(np.max(np.abs(classloss_difference-delta_gain_classes)))
    assert abs(incorrectly_pooled-weighted)>1e-4
    assert class_discrepancy>1e-4
    return {"status":"PASS","scope":"synthetic algebra only; no research input read or fit",
        "exact_identity_max_errors":errors,
        "unequal_block_cell_counts_tested":True,
        "fold_specific_pair_distributions_tested":True,
        "wrong_cross_region_coefficient_pooling_discrepancy":float(incorrectly_pooled-weighted),
        "different_valid_class_allocation_discrepancy":class_discrepancy,
        "notes":["Pair distributions and coefficients must retain fold until products are formed.",
            "Class loss differences and delta-Q class gains are different allocations of cross terms; only total sums must coincide.",
            "Signed attribution is descriptive loss bookkeeping, not a causal or variance-explained partition."]}


if __name__=="__main__":
    result=run()
    Path(__file__).with_name("review_synthetic_attribution.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,indent=2,allow_nan=False))
