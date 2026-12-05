// Run at repo root: node prospective/integrated_3d_sdm/U4A_score.cjs
const fs=require('fs'),crypto=require('crypto');
const spec={
  "counts": [
    "prospective/integrated_3d_sdm/U4A_san_rafael_counts.csv",
    "3ca2e6239f9cc21ccb23c3781c12c024090b729c"
  ],
  "md": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/multidimensional_sdm_v1/RESULT_20261205.json",
    "0a681092fe49203325dba08a5cc8c67c83c68d47"
  ],
  "jdf": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json",
    "b55265000636c27c0385b86e3c3805ff57fc660c"
  ]
};
const raw={};for(const [k,[path,sha]] of Object.entries(spec)){const b=fs.readFileSync(path);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('pin mismatch '+k);raw[k]=b.toString('utf8');}
function score(raw){
const md=JSON.parse(raw.md),jdf=JSON.parse(raw.jdf).full;
const rows=raw.counts.trim().split(/\r?\n/).slice(1).map(l=>{const [name,...v]=l.split(",");return {name,s:name.toLowerCase().trim().replace(/\s+/g,"_"),y:v.slice(0,4).map(Number),n:+v[4]}});
if(rows.length!==29||rows.some(r=>r.y.reduce((a,b)=>a+b,0)!==r.n)||rows.reduce((s,r)=>s+r.n,0)!==448)throw Error("source");
const models=["Z","K","W","D"];const coeff=md.coefficients;const normerr={max:0,midpoint_refinement:0};
const roster=new Map(jdf.species.map((s,i)=>[s,i]));
function dot(a,b){if(a.length!==b.length)throw Error("dimension "+a.length+" "+b.length);return a.reduce((s,x,i)=>s+x*b[i],0)}
function eta(m,r,z){if(m==="Z")return 0;const L=jdf.L[roster.get(r.s)],t=(z-17.5)/10,h=t*t;const v=[t,h,...L.map(x=>x*t),...L.map(x=>x*h)];if(m==="W"||m==="D"){const [fl,pf,ar,d3,d5]=jdf.scaled[r.s],f=m==="W"?[fl,pf,ar]:[fl,pf,d3,d5];v.push(...f.map(x=>x*t),...f.map(x=>x*h))}return dot(v,coeff[m]);}
const gn=[-Math.sqrt(3/5),0,Math.sqrt(3/5)],gw=[5/9,8/9,5/9];
function rate(m,r,a,b,refine){let v=0;for(let j=0;j<7;j++){const lo=Math.max(a,5*j),hi=Math.min(b,5*(j+1));if(hi<=lo)continue;let k=refine?32:1;for(let u=0;u<k;u++){let x=lo+(hi-lo)*u/k,y=lo+(hi-lo)*(u+1)/k;for(let q=0;q<3;q++)v+=Math.exp(eta(m,r,(x+y)/2+(y-x)/2*gn[q]))*(y-x)/2*gw[q]/(b-a)}}return v}
function pred(m,r,bands,mult,refine){const a=bands.map(([lo,hi],i)=>rate(m,r,lo,hi,refine)*(i>=2?mult:1)),sum=a.reduce((s,x)=>s+x,0),p=a.map(x=>x/sum);normerr.max=Math.max(normerr.max,Math.abs(p.reduce((s,x)=>s+x,0)-1));return p;}
function ce(y,p){return -y.reduce((s,x,i)=>s+(x?x*Math.log(p[i]):0),0)}
const out=[];const rosters=[];
for(const cut of [1,5,10]){const elig=rows.filter(r=>r.n>=cut),rs=elig.filter(r=>roster.has(r.s));rosters.push({cut,source_labels:elig.length,source_captures:elig.reduce((s,r)=>s+r.n,0),matched_labels:rs.length,matched_captures:rs.reduce((s,r)=>s+r.n,0),labels:rs.map(r=>r.s),training_matched:rs.filter(r=>md.training_taxa.includes(r.s)).map(r=>r.s),unmatched:elig.filter(r=>!roster.has(r.s)).map(r=>r.name)});
for(const [geo,bands] of [["methods",[[.5,3],[3,5.5],[5.5,8],[8,10.5]]],["table4",[[0,2.5],[2.5,5],[5,7.5],[7.5,10]]]])for(const mult of [.5,1,2]){
const metrics={};const details=[];for(const r of rs){const y=r.y.map(x=>x/r.n),pp={};for(const m of models){const p=pred(m,r,bands,mult,false),p2=pred(m,r,bands,mult,true);normerr.midpoint_refinement=Math.max(normerr.midpoint_refinement,...p.map((v,i)=>Math.abs(v-p2[i])));pp[m]={p,ce:ce(y,p),tv:p.reduce((s,x,i)=>s+Math.abs(x-y[i]),0)/2};}details.push({species:r.s,n:r.n,observed:y,models:pp});}
for(const m of models){const n=details.length,N=details.reduce((s,r)=>s+r.n,0);metrics[m]={CE:details.reduce((s,r)=>s+r.models[m].ce,0)/n,TV:details.reduce((s,r)=>s+r.models[m].tv,0)/n,count_CE:details.reduce((s,r)=>s+r.n*r.models[m].ce,0)/N,count_TV:details.reduce((s,r)=>s+r.n*r.models[m].tv,0)/N}}
out.push({cut,geo,upper_effort_multiplier:mult,metrics,details});
}}
return {status:"EXTERNAL_LOW_HEIGHT_DIAGNOSTIC_ONLY",models,rosters,scenarios:out,checks:normerr,note:"Frozen full MD1 coefficients, no refit. Nominal effort; not true flight height or occupancy. J not scored without colocated PAVD/canopy. One pooled archive, no site-level replication."}
}
console.log(JSON.stringify(score(raw),null,2));
