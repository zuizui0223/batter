// Outcome-aware oracle diagnostics; observed target allocations enter corrections; NOT held-out predictions or causal evidence.
// Run from a clone with pinned commits available: node prospective/held_forest_configuration_spine/fd_error_geometry_20261212.cjs
const {execFileSync}=require('child_process');
const refs=[
  {
    "ref": "d2c5cd72950225e32e5fd27b936d37399b3d9524",
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json"
  },
  {
    "ref": "cc376a975189a77c63a17bfd948aad15408f8b2d",
    "path": "prospective/held_forest_configuration_spine/strong_fd_capture_5_ledger.json"
  },
  {
    "ref": "cc376a975189a77c63a17bfd948aad15408f8b2d",
    "path": "prospective/held_forest_configuration_spine/strong_fd_capture_10_ledger.json"
  },
  {
    "ref": "cc376a975189a77c63a17bfd948aad15408f8b2d",
    "path": "prospective/held_forest_configuration_spine/strong_fd_acoustic_5_ledger.json"
  },
  {
    "ref": "cc376a975189a77c63a17bfd948aad15408f8b2d",
    "path": "prospective/held_forest_configuration_spine/strong_fd_acoustic_10_ledger.json"
  }
];
const run=function run(src){
 const traits=JSON.parse(src[0]).full.scaled;
 const mean=a=>a.reduce((s,x)=>s+x,0)/a.length,sd=a=>Math.sqrt(mean(a.map(x=>(x-mean(a))**2))),logit=x=>Math.log(x/(1-x)),sig=x=>1/(1+Math.exp(-x)),group=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);m.set(k,[...(m.get(k)||[]),x])}return [...m.values()]};
 const order=q=>q.map((_,i)=>i).sort((i,j)=>q[i]-q[j]||i-j);
 const assign=(rank,dist)=>{let ix=order(rank),v=dist.slice().sort((a,b)=>a-b),z=rank.slice();for(let i=0;i<ix.length;i++)z[ix[i]]=v[i];return z};
 const tie=q=>order(q).some((j,i,a)=>i>0&&Math.abs(q[j]-q[a[i-1]])<1e-12);
 let checks=0,maxError=0;
 function check(x,y){let e=Math.abs(x-y);checks++;maxError=Math.max(maxError,e);if(!(e<1e-9))throw Error("identity/replay failed: "+x+" vs "+y)}
 function metric(roster,q,idx){let m=mean(q),S=sd(q)**2,V=0,C=0;for(let k of idx){let z=roster.map(s=>traits[s][k]),u=mean(z);V+=mean(z.map(x=>(x-u)**2));C+=mean(z.map((x,i)=>(x-u)*(q[i]-m)))**2}let R=S/(m*(1-m)),G=S>1e-20?C/(S*V):0,F=C/(m*(1-m)*V);check(F,R*G);return {F,R,G}}
 function evaluate(r){if(r.donor_forests.includes(r.forest))throw Error("target leakage");let a=r.target_q,b=r.m1_q,rankfixed=assign(a,b),distfixed=assign(b,a),x=b.map(logit),y=a.map(logit),u=mean(y),v=mean(x),sx=sd(x),sy=sd(y);if(!(sx>0))return null;
 let qShift=x.map(z=>sig(z+u-v)),qScale=x.map(z=>sig(v+(z-v)*sy/sx)),qBoth=x.map(z=>sig(u+(z-v)*sy/sx));
 let o={forest:r.forest,panel:r.panel,roster:r.roster,tied:tie(a)||tie(b),metrics:{}};
 for(let [k,idx] of [["digit",[3,4]],["pf",[1]]]){
 let A=metric(r.roster,a,idx),B=metric(r.roster,b,idx),C=metric(r.roster,rankfixed,idx),D=metric(r.roster,distfixed,idx);
 check(A.F,r.obs[k]);check(B.F,r.pred.M1[k]);check(C.R,B.R);check(D.R,A.R);let err=z=>Math.abs(z-A.F),base=err(B.F),rankfix=err(C.F),distfix=err(D.F),dr=(B.R-A.R)*(B.G+A.G)/2,dg=(B.G-A.G)*(B.R+A.R)/2;
 check(dr+dg,B.F-A.F);let rs=(base-rankfix+distfix)/2,ds=(base-distfix+rankfix)/2;check(rs+ds,base);
 o.metrics[k]={base,rankfix,distfix,shift:err(metric(r.roster,qShift,idx).F),scale:err(metric(r.roster,qScale,idx).F),both:err(metric(r.roster,qBoth,idx).F),rankshap:rs,distshap:ds,Robs:A.R,Rpred:B.R,Gobs:A.G,Gpred:B.G,Rterm:dr,Gterm:dg,absR:Math.abs(dr),absG:Math.abs(dg),oracleR:err(A.R*B.G),oracleG:err(B.R*A.G),obs_logit_sd:sy,pred_logit_sd:sx};
 }return o}
 function summarize(rows){if(!rows.length)return {n:0};let keys=Object.keys(rows[0].metrics.digit);let forests=group(rows,r=>r.forest).map(rs=>{let p=group(rs,r=>r.panel);return {forest:rs[0].forest,metrics:Object.fromEntries(["digit","pf"].map(k=>[k,Object.fromEntries(keys.map(z=>[z,mean(p.map(xs=>mean(xs.map(x=>x.metrics[k][z]))))]))]))}});let metrics=Object.fromEntries(["digit","pf"].map(k=>{let z=Object.fromEntries(keys.map(key=>[key,mean(forests.map(f=>f.metrics[k][key]))]));z.rankshare=z.rankshap/z.base;z.alignment_absolute_share=z.absG/(z.absR+z.absG);z.comparisons={};for(let t of ["rankfix","distfix","shift","scale","both","oracleR","oracleG"]){let d=forests.map(f=>f.metrics[k].base-f.metrics[k][t]);z.comparisons[t]={gain:mean(d),wins:d.filter(x=>x>1e-12).length,min_delete:forests.length>1?Math.min(...d.map((_,i)=>mean(d.filter((_,j)=>i!==j)))):null}}return [k,z]}));return {n:rows.length,forests:forests.length,taxa:new Set(rows.flatMap(x=>x.roster)).size,ties:rows.filter(x=>x.tied).length,metrics,forest_metrics:forests}}
 let out={};for(let i=1;i<src.length;i++){let rows=JSON.parse(src[i]).matched,evals=rows.map(evaluate),valid=evals.filter(Boolean),k=["capture5","capture10","acoustic5","acoustic10"][i-1];out[k]={excluded_zero_pred_spread:rows.length-valid.length,...summarize(valid)};if(i===1){out.capture5_no_ties=summarize(valid.filter(r=>!r.tied));out.capture5_min5=summarize(valid.filter(r=>r.roster.length>=5))}}
 check(out.capture5.metrics.digit.base,0.07807890207880275);check(out.capture5.metrics.pf.base,0.09009773368497663);
 return {checks,maxError,results:out}
};
const src=refs.map(x=>execFileSync('git',['show',x.ref+':'+x.path],{encoding:'utf8',maxBuffer:4194304}));
console.log(JSON.stringify({sources:refs,...run(src)},null,2));
