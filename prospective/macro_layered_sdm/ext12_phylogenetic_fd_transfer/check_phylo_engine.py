"""Synthetic-only functional checks. Never imports or reads research data."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from phylo_engine import (
    GaussianPrediction, ModelInputError, ModelFitError, OptimizerConfig,
    fit_fixed_covariance, fit_iid, fit_taxonomy, fit_phylogeny,
    conditional_predict, predict_iid, predict_taxonomy, predict_phylogeny,
    standardize_prediction, expected_pair_distances, expected_rao_q,
    taxonomy_kernel, _choose,
)


def check_all():
    rng=np.random.default_rng(12062026)
    report={"scope":"synthetic_only_no_research_data_read_or_fit","checks":{}}
    def close(name,x,y,rtol=1e-10,atol=1e-10):
        np.testing.assert_allclose(x,y,rtol=rtol,atol=atol)
        report["checks"][name]={"pass":True,"max_absolute_error":float(np.max(np.abs(np.asarray(x)-np.asarray(y))))}
    def rejects(name,function,kind=ModelInputError):
        try:function()
        except kind as e:report["checks"][name]={"pass":True,"reason":str(e)}
        else:raise AssertionError(name+" did not reject invalid input")
    n=24;m=8
    family=np.array(["F"+str(i//8) for i in range(n)])
    genus=np.array(["G"+str(i//4) for i in range(n)])
    y=rng.normal(size=(n,2))@np.array([[.7,.2],[0,.45]])+np.array([1.7,1.1])
    iid=fit_iid(y)
    close("IID_intercept",iid.intercept,y.mean(axis=0))
    close("IID_axis_covariance",iid.axis_covariance,np.cov(y,rowvar=False,ddof=1))
    expected_obj=2*np.log(n)+(n-1)*np.linalg.slogdet(np.cov(y,rowvar=False,ddof=1))[1]
    close("IID_REML_objective",iid.objective,expected_obj)
    pred_iid=predict_iid(iid,m)
    weights=rng.uniform(size=(5,m));weights[0]=0;weights[0,0]=1
    prob=weights/weights.sum(axis=1,keepdims=True)
    qi=expected_rao_q(pred_iid,weights)
    close("IID_expected_Q_includes_dispersion",qi["expected"],2*np.trace(iid.axis_covariance)*(1-(prob*prob).sum(axis=1)))
    close("IID_plugin_Q_zero",qi["plugin"],np.zeros(5))
    close("IID_prediction_C",pred_iid.row_covariance,np.eye(m)+np.ones((m,m))/n)

    # Independent dense solve verifies GLS, universal kriging, and axis covariance.
    loading=rng.normal(size=(n+m,7))
    k=loading@loading.T+np.eye(n+m)*.8
    k=k/np.sqrt(np.diag(k)[:,None]*np.diag(k)[None,:])
    v=.3*np.eye(n+m)+.7*k
    fixed=fit_fixed_covariance(y,v[:n,:n])
    inv=np.linalg.inv(v[:n,:n]);one=np.ones(n)
    beta=(one@inv@y)/(one@inv@one)
    residual=y-beta
    s=residual.T@inv@residual/(n-1)
    cross=v[n:,:n];held=v[n:,n:]
    gap=np.ones(m)-cross@inv@one
    mean=beta+cross@inv@residual
    c=held-cross@inv@cross.T+np.outer(gap,gap)/(one@inv@one)
    pred=conditional_predict(fixed,cross,held)
    close("GLS_intercept_dense_reference",fixed.intercept,beta)
    close("axis_covariance_dense_reference",fixed.axis_covariance,s)
    close("kriging_mean_dense_reference",pred.mean,mean)
    close("universal_C_dense_reference",pred.row_covariance,c)
    assert np.linalg.eigvalsh(pred.row_covariance).min()>0
    report["checks"]["prediction_PSD"]={"pass":True,"minimum_eigenvalue":float(np.linalg.eigvalsh(pred.row_covariance).min())}
    dist=expected_pair_distances(pred)
    q=expected_rao_q(pred,weights)
    direct=np.einsum("ij,jk,ik->i",prob,dist["expected"],prob)
    close("Q_pair_sum_moment_identity",q["expected"],direct)
    close("Q_decomposition",q["expected"],q["plugin"]+q["uncertainty"])
    close("distance_self_zero",np.diag(dist["expected"]),np.zeros(m))
    close("single_species_Q_zero",q["expected"][:1],np.zeros(1))
    perm=rng.permutation(m)
    pp=GaussianPrediction(pred.mean[perm],pred.row_covariance[np.ix_(perm,perm)],pred.axis_covariance,{})
    close("species_order_invariance",expected_rao_q(pp,weights[:,perm])["expected"],q["expected"])
    translated=GaussianPrediction(pred.mean+1e5,pred.row_covariance,pred.axis_covariance,{})
    close("Q_translation_invariance",expected_rao_q(translated,weights)["expected"],q["expected"],atol=1e-8)
    mean0=np.array([1.8,.9]);sd0=np.array([.35,.65])
    standardized=standardize_prediction(pred,mean0,sd0)
    close("postfit_mean_standardization",standardized.mean,(pred.mean-mean0)/sd0)
    close("postfit_S_standardization",standardized.axis_covariance,pred.axis_covariance/np.outer(sd0,sd0))
    close("postfit_C_unchanged",standardized.row_covariance,pred.row_covariance)
    std_dist=expected_pair_distances(standardized)
    close("standardized_Q_pair_identity",expected_rao_q(standardized,weights)["expected"],np.einsum("ij,jk,ik->i",prob,std_dist["expected"],prob))

    # Gaussian simulation checks the joint-covariance contribution using independent draws.
    r=40000
    draws=pred.mean+np.einsum("ij,rjk,lk->ril",np.linalg.cholesky(pred.row_covariance),rng.normal(size=(r,m,2)),np.linalg.cholesky(pred.axis_covariance))
    p=prob[1]
    drawmean=np.einsum("i,rij->rj",p,draws)
    draw_q=2*(np.einsum("i,rij,rij->r",p,draws,draws)-np.einsum("ri,ri->r",drawmean,drawmean))
    stderr=float(draw_q.std(ddof=1)/np.sqrt(r));error=float(draw_q.mean()-q["expected"][1])
    assert abs(error)<5*stderr
    report["checks"]["Gaussian_Q_Monte_Carlo"]={"pass":True,"draws":r,"absolute_error":abs(error),"standard_error":stderr,"error_in_standard_errors":error/stderr}

    tax=fit_taxonomy(y,family.tolist(),genus.tolist())
    phy=fit_phylogeny(y,k[:n,:n])
    assert tax.optimization["converged"] and phy.optimization["converged"]
    assert tax.parameters["w0"]>=1e-6 and min(tax.parameters.values())>=0
    close("TAX_weights_sum",sum(tax.parameters.values()),1)
    assert 0<=phy.parameters["lambda"]<=1
    assert tax.objective <= iid.objective+1e-8 and phy.objective<=iid.objective+1e-8
    report["checks"]["optimization_feasibility_and_IID_nesting"]={"pass":True,"IID_objective":iid.objective,"TAX_objective":tax.objective,"PHY_objective":phy.objective,"TAX_parameters":tax.parameters,"PHY_parameters":phy.parameters}
    fh=["F0","F0","F1","F1","F2","F2","Fnew","Fnew"]
    gh=["G0","Gnew0","G2","Gnew1","G4","Gnew2","Gnew3","Gnew3"]
    taxpred=predict_taxonomy(tax,fh,gh)
    phypred=predict_phylogeny(phy,k[n:,:n],k[n:,n:])
    assert taxpred.mean.shape==(m,2) and phypred.mean.shape==(m,2)
    assert np.linalg.eigvalsh(taxpred.row_covariance).min()>-1e-9
    report["checks"]["all_held_predictions_finite"]={"pass":bool(np.isfinite(taxpred.mean).all() and np.isfinite(phypred.mean).all())}

    # Changing hidden responses cannot enter fitting or prediction: only train rows supplied.
    full_y=np.vstack([y,rng.normal(size=(m,2))])
    modified=full_y.copy();modified[n:]+=1e7
    phy2=fit_phylogeny(modified[:n],k[:n,:n])
    pred2=predict_phylogeny(phy2,k[n:,:n],k[n:,n:])
    assert phy2.train_traits_sha256==phy.train_traits_sha256
    close("held_trait_perturbation_no_leakage_mean",pred2.mean,phypred.mean,atol=0,rtol=0)
    close("held_trait_perturbation_no_leakage_covariance",pred2.row_covariance,phypred.row_covariance,atol=0,rtol=0)
    ycopy=y.copy();fitcopy=fit_iid(ycopy);before=predict_iid(fitcopy,2).mean.copy();ycopy[:]=1e8
    close("fitted_parameters_do_not_alias_mutable_input",predict_iid(fitcopy,2).mean,before,atol=0,rtol=0)
    rejects("collinear_axes_stop",lambda:fit_iid(np.column_stack([np.arange(8),np.arange(8)*2])))
    rejects("missing_taxonomy_stop",lambda:fit_taxonomy(y,list(family[:-1])+[None],genus.tolist()))
    rejects("inconsistent_genus_family_stop",lambda:taxonomy_kernel(["F1","F2"],["Gsame","Gsame"],w0=.5,wF=.25,wG=.25))
    rejects("invalid_cross_even_if_universal_C_masks_it",lambda:conditional_predict(iid,-np.ones((1,n)),np.ones((1,1))))
    rejects("zero_weight_cell_stop",lambda:expected_rao_q(pred,np.zeros(m)))
    singular=fit_phylogeny(y,np.ones((n,n)))
    assert any(x["lambda"]==1 for x in singular.optimization["invalid_evaluations"])
    assert singular.optimization["jitter_added"]==0
    report["checks"]["singular_PHY_endpoint_no_jitter"]={"pass":True,"selected_lambda":singular.parameters["lambda"]}
    candidates=[{"valid":True,"optimizer_success":True,"objective":0.,"parameters":{"lambda":0.},"method":"endpoint"},
                {"valid":True,"optimizer_success":False,"objective":-1.,"parameters":{"lambda":.4},"method":"failed"}]
    rejects("better_unconverged_candidate_stops",lambda:_choose(candidates,OptimizerConfig()),ModelFitError)
    json.dumps(tax.summary(),allow_nan=False);json.dumps(phy.summary(),allow_nan=False)
    report["checks"]["optimization_metadata_JSON_finite"]={"pass":True}
    assert all(v["pass"] for v in report["checks"].values())
    report["status"]="PASS";report["check_count"]=len(report["checks"])
    return report


if __name__=="__main__":
    result=check_all()
    path=Path(__file__).with_name("phylo_engine_synthetic_checks.json")
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,indent=2,allow_nan=False))
