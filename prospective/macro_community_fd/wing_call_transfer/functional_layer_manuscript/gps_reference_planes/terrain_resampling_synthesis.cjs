// Apply the already-frozen exploratory within-source admission rule to aggregate receipts.
function summarize(receipts){
  const need=(x,m)=>{if(!x)throw Error(m)};
  need(receipts.length===2&&new Set(receipts.map(r=>r.panel)).size===2,"two panel receipts");
  return {panels:receipts.map(r=>{
    const rows=(r.analyses||[]).map(a=>{
      const p=a.prediction||{},i=a.contrast_interval?.at(-1);
      const sign=i&&i[0]>0?1:i&&i[1]<0?-1:0;
      const contrasts=[p.shared_minus_separate,p.Z0_minus_separate];
      const predictive=p.status==="SCORED"&&p.held_individuals===a.eligible_individuals
        &&contrasts.every(c=>c&&c.gain>0&&c.interval[0]>0&&c.omit_range[0]>0)
        &&p.positive_both>=Math.ceil(.8*a.eligible_individuals);
      return {scheme:a.scheme,surface:a.surface,lags:a.lags,status:a.status,stop_reason:a.stop_reason,
        candidate_windows:a.candidate_windows,complete_windows:a.complete_windows,eligible_windows:a.eligible_windows,
        eligible_individuals:a.eligible_individuals,actual_lag_quantiles_s:a.actual_lag_quantiles_s,
        abs_terrain_delta_quantiles_m:a.abs_terrain_delta_quantiles_m,terrain_rms_m:a.terrain_rms_m,
        beta:a.beta,beta_interval:a.beta_interval,long_minus_short:a.long_minus_short,contrast_interval:a.contrast_interval,
        bootstrap_valid:a.bootstrap_valid,bootstrap_stop:a.bootstrap_stop,prediction_status:p.status,MAE:p.MAE,
        MAE_by_lag:p.MAE_by_lag,shared_minus_separate:p.shared_minus_separate,Z0_minus_separate:p.Z0_minus_separate,
        positive_both:p.positive_both,predictive_gate:!!predictive,slope_interval_direction:sign};
    });
    let primary=rows.find(a=>a.scheme==="1_vs_300"&&a.surface==="native"),nested=rows.find(a=>a.scheme==="nested_all"&&a.surface==="native");
    let sameNested=nested?.status!=="EVALUATED"||Math.sign(nested.long_minus_short.at(-1))===Math.sign(primary?.long_minus_short?.at(-1));
    let gate=primary?.status==="EVALUATED"&&primary.predictive_gate&&primary.slope_interval_direction!==0&&sameNested;
    return {panel:r.panel,taxon:r.taxon,status:r.status,error_type:r.error_type,reason:r.reason,native_replay:r.native_replay,
      raw_rows:r.raw_rows,retained_fixes:r.retained_fixes,continuity_segments:r.continuity_segments,candidate_window_support:r.candidate_window_support,
      rows,primary_gate:gate?"EXPLORATORY_CANDIDATE":primary?.status==="EVALUATED"?"FAIL":"SUPPORT_OR_SOURCE_STOP",
      same_nested_direction_if_evaluable:sameNested};
  })};
}
if(typeof module!=="undefined")module.exports={summarize};
if(typeof require!=="undefined"&&require.main===module){const fs=require("fs");let r=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));fs.writeFileSync(process.argv[3],JSON.stringify(summarize(r.receipts),null,2)+"\n")}
