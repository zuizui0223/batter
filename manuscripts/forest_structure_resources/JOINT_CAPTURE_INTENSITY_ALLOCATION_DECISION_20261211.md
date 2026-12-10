# Joint capture intensity and vertical allocation — decision
2026-12-11 JST. Decision JOINT_OBSERVATION_MODEL_IMPLEMENTED / AMANA_INTENSITY_CHANGE_REFERENCE_EXCESS / IGAPO_ADDITIONAL_ALLOCATION_REFERENCE_EXCESS / MADRE_FOCAL_UNRESOLVED / RESOURCE_AND_DETECTION_MECHANISM_UNIDENTIFIED.

Protocol 90e6cee268060065c407e1ed3753bde0bba7d501; executable 25a7e97d70caca54fc8e4f78a3f6dc80f7423bbb; executed result 1e59052cd9a2d7aad7c3563e2be949f8ec3301b2 (blob b0fce2e0e2db7deacd62776e7866fc828785161f); independent readback 9b9176daaeae44c72fa059a0e9f0027eabd4814b. Connected JS execution; standalone Node CLI not separately executed. Three exact source blobs; 604 source checks, 6 focal count replays, 30123 fits including synthetic zero/boundary cases and 29994 Poisson bootstrap species tables, 120492 likelihood-factorization checks (max absolute error2.27e-13), 30121 Q profile checks (max scaled residual3.95e-16), 140 exact conditional states. Separate saved-fit KKT, likelihood, BigInt hypergeometric and bootstrap-tail readback 20450 checks, maximum scaled arithmetic error1.14e-13; no positive KKT boundary violation. Not a second stochastic replay, new primary transcription, new field data, or calibrated biological test.

## Model and observation-scale estimands
Use positive nominal exposure e in thousands of scheduled m2 net-hours. Independent Poisson Y_hz ~ Pois(e_hz I_h q_hz), where q_hL=1-q_hU and I_h is the sum of two layer-specific capture rates. I is not an area/volume-weighted population total, visitation rate or true abundance; q is the exposure-adjusted recorded allocation, not actual flight height. N_h=sum_zY_hz is Poisson with mean I_h[e_hL(1-q_hU)+e_hU q_hU]. Conditional U_h|N_h is binomial with success e_hU q_hU/[e_hL(1-q_hU)+e_hU q_hU]. These factors are exactly the original joint likelihood, not two independent ecological outcomes. When efforts differ by layer, raw totals do not estimate I independently of q. Both parameters can be estimated for the observed two rates given nominal e, but biological intensity, relative detectability, resource supply and resource placement are not separately identified. No data on actual ripe fruit height/amount or detection have been added.

B: neither I nor q changes; I: I changes, q shared; Q: I shared, q changes; IQ: both free. Four, three and two free parameters per species for IQ, I/Q and B respectively (interior); boundary cases allowed. The two restricted models I/Q have equal dimensionality. Fit B/I/IQ analytically, Q by concave shared-I profile with stable analytic allocation root and boundary handling. Verify KKT in original rate coordinates. Saturated IQ estimates each observed count divided by nominal exposure; exact fit is definitional, not evidence for generalization. No shrinkage, prediction or atlas extension. 

## Fixed focal pair, nominal exposure
I ratios (flooded-type/nonflooded) and adjusted q change (percentage points):
| contrast | A. planirostris I ratio | A. planirostris delta q pp | C. perspicillata I ratio | C. perspicillata delta q pp |
|---|---:|---:|---:|---:|
| Amanã varzea |12.14359|-14.42308|1.58667|32.01681|
| Amanã igapo |2.54359|3.72208|3.61333|49.04059|
| Madre Selva |.95261|-.05659|.58333|-13.26531|

Loss D=2(log L_IQ-log L_restricted), lower is closer to saturated fit. I-only loss reflects restriction on q, Q-only loss restriction on I. These losses are not an additive variance decomposition because the model parameters share the exposure-adjusted likelihood.
| contrast | neither B | I-only | Q-only | exact reference tail for constant q (I) | fitted Q null bootstrap tail |
|---|---:|---:|---:|---:|---:|
| Amanã varzea |135.54551|4.76087|80.23387|.100212|.0002|
| Amanã igapo |30.03067|10.94332|29.14772|.00686968|.0002|
| Madre Selva |6.24814|2.00728|3.35501|.434693|.1914|

Exact I reference conditions on each species' two habitat totals and pooled upper total; sum two species' conditional likelihood-ratio deviances with product hypergeometric probabilities. Q reference uses 4,999 tables under each fitted fixed-intensity null per contrast, independently simulated per species, and sums refit deviances for the two species. Zero exceedances for Amanã Q contrasts imply plus-one .0002 (not p=0 or exact significance). Approximate fitted-null parametric bootstrap, no calibration for station/night clustering, recaptures, uncertain actual uptime or catchability; no ecological inferential p-values or equivalence claims. Outcome-aware fixed pair and shared Amanã baseline; not independent forest tests. 
Varzea: constant-I restriction especially poor, driven by A. planirostris Q loss77.8122 of80.2339; q restriction not excluded by nominal count-level reference. Igapo: both restrictions have nominal count-level reference excess, primarily C. perspicillata (I loss10.8636 of10.9433; exact individual tail .00219006; Q loss24.5261 of29.1477; bootstrap tail .0002). Madre: neither focal restriction excluded by nominal references; not evidence of invariance. This distinguishes recorded intensity response from allocation, not a direct explanation of why forest types differ.

## Wider literal shared taxa and exposure sensitivity
All source taxa with >=5 captures in both contexts; no trait gate and no uncertain identification labels. Retain within-source names rather than make new aliases. Conditional on recorded shared taxa, not full community; overlapping cutoffs/contrasts are not independent. 
| contrast | shared taxa | records | I increases | I-only loss | Q-only loss |
|---|---:|---:|---:|---:|---:|
| varzea |4|264|4/4|14.73553|98.65793|
| igapo |6|202|4/6|22.80511|45.31450|
| Madre Selva |9|413|2/9|13.01615|19.43926|
Strict >=10: varzea same four/264, igapo four/168 (I-only10.95596, Q-only35.00688), Madre six/356 (I-only12.12267, Q-only6.60515). Thus stronger intensity restriction loss in both Amanã contrasts survives both cutoffs and common flooded exposure multipliers .8,1,1.25; Madre comparison depends on roster and effort. In focal data, common exposure multiplier changes absolute intensity ratios (e.g. Madre Artibeus can switch sign at .8) while conditional q and its exact reference are invariant. Q-only losses change with nominal effort. No bootstrap at alternative effort or all-taxon arms; cannot claim robust reference tail under sensitivity. No independent pooled inference across species or forests.

## Next stage and boundary
This is the fitted observation layer needed before a true joint resource SDM. The next discriminating empirical test requires colocated actual fruit crop/position, effort, calibrated layer detection and repeated independent station/date units. Then compare a shared total-response model, placement-response model and their interaction with traits, holding out whole sites/campaigns. No identification of T versus placement from the present likelihood when resource variables and response functions are unmeasured, even though the two observed rate components are estimable. Avoid proxy-only refits, unverified station joins, installing fitted resource coefficients, or treating a saturated count fit as a validated 3D prediction. Main manuscript, previous analyses, operational atlas unchanged. New files confined to research manuscript branch.
