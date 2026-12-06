// Replay from repository root: node prospective/canopy_reference_height/integrated_synthesis_20261206/lit1_direct_fd.cjs
const {execFileSync}=require('child_process'),crypto=require('crypto');
function run(text) {
const r=JSON.parse(text),avg=x=>x.reduce((a,b)=>a+b,0)/x.length;const out={};let replay=0,exclusion=0;const models=["Z","U","S","F"];
for(const [scenario,x] of Object.entries(r.results)){
 const transforms={};
 for(const transform of Object.keys(x.summary)){
 const domains={};
 for(const domain of ["skeletal","acoustic"]){
  const rows=Object.entries(x.by_forest).filter(([f,v])=>v[transform]&&v[transform][domain]);
  if(rows.length<2)continue;
  const by=rows.map(([f,v])=>{const obs=v[transform][domain].observed,others=rows.filter(([g])=>g!==f).map(([g,u])=>({forest:g,fd:u[transform][domain].observed}));if(others.some(o=>o.forest===f))throw Error("leakage");exclusion++;let z=others.map(o=>o.fd),crps=avg(z.map(a=>Math.abs(a-obs)))-.5*avg(z.flatMap(a=>z.map(b=>Math.abs(a-b))));if(crps< -1e-12)throw Error("negative CRPS");let scores=Object.fromEntries(models.map(m=>[m,v[transform][domain].predictive[m].crps]));return {forest:f,observed:obs,donors:others,donor_mean:avg(z),direct_crps:crps,direct_point_absolute_error:Math.abs(avg(z)-obs),...scores}});
  const summarize=rows=>({n:rows.length,direct:avg(rows.map(o=>o.direct_crps)),...Object.fromEntries(models.map(m=>[m,avg(rows.map(o=>o[m]))])),direct_point_absolute_error:avg(rows.map(o=>o.direct_point_absolute_error)),U_vs_direct_gain:avg(rows.map(o=>o.direct_crps-o.U)),U_vs_direct_positive:rows.filter(o=>o.U<o.direct_crps).length});
  const summary=summarize(by);for(const m of models)replay=Math.max(replay,Math.abs(summary[m]-x.summary[transform][domain].predictive[m].crps));
  const deletion=Object.fromEntries(by.map(o=>[o.forest,summarize(by.filter(p=>p.forest!==o.forest))]));
  domains[domain]={summary,by_forest:by,deletion};
 }
 transforms[transform]=domains;
 }
 out[scenario]=transforms;
}
if(replay>1e-12)throw Error("score replay mismatch "+replay);
const p=out.primary.integral,gate=["skeletal","acoustic"].every(d=>p[d].summary.U_vs_direct_gain>0&&p[d].summary.U_vs_direct_positive>p[d].summary.n/2);
return {status:"DIRECT_FD_REFERENCE_DIAGNOSTIC",gate,audit:{replay_max_abs_error:replay,exclusion_checks:exclusion},results:out};
}
const source={"ref":"41db21afe2cf47b808d93b635679ffcc8f80d927","path":"prospective/canopy_reference_height/VNV5_RESULT_20261206.json","blob":"75a1abb7d060699755b77470edda9d1d6100c955"};const raw=execFileSync('git',['show',source.ref+':'+source.path],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex')!==source.blob)throw Error('pin');const r=run(raw.toString('utf8'));r.source=source;r.protocol_commit='c578e5ed972ff6495ba821732cb81add96da0dca';console.log(JSON.stringify(r,null,2));