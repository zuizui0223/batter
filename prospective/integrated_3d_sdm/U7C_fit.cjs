// node prospective/integrated_3d_sdm/U7C_fit.cjs from repository root
const fs=require('fs'),crypto=require('crypto');
const pins={
  "ann": [
    "prospective/integrated_3d_sdm/U7C_pereira_annex.csv",
    "89954c59612739993b9f4693fb9c0a6f098a343e"
  ],
  "field": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv",
    "e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
  ],
  "jdf": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json",
    "b55265000636c27c0385b86e3c3805ff57fc660c"
  ]
};
const raw={};for(const [k,[p,h]] of Object.entries(pins)){const b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==h)throw Error('pin '+k);raw[k]=b.toString('utf8');}
function run(raw){
const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length,assert=(x,m)=>{if(!x)throw Error(m)},norm=x=>x.trim().toLowerCase().replace(/\s+/g,"_");
function csv(s){let [h,...r]=s.trim().split(/\r?\n/).map(l=>l.split(","));return r.map(a=>{assert(a.length===h.length,"CSV");return Object.fromEntries(h.map((k,i)=>[k,a[i]]))})}
const contexts=["TF_low","VZ_low","IG_low","TF_high"],rows=csv(raw.ann).map(r=>({s:norm(r.source_label),source:r.source_label,y:contexts.map(k=>[+r[k+"_U"],+r[k+"_C"]]),flooded_high_U:[+r.VZ_high_U,+r.IG_high_U]}));
assert(rows.length===60&&new Set(rows.map(r=>r.s)).size===60,"row identity");
const totals=contexts.map((k,i)=>[sum(rows.map(r=>r.y[i][0])),sum(rows.map(r=>r.y[i][1]))]);assert(JSON.stringify(totals)===JSON.stringify([[138,49],[217,72],[110,51],[180,88]]),"published margins");
const old=csv(raw.field).filter(r=>r.forest==="Amana"&&r.method==="capture"),oldMap=new Map(old.map(r=>[r.source_species,r]));let exact=rows.filter(r=>oldMap.has(r.s));assert(exact.length===49&&exact.every(r=>sum(r.y.map(v=>v[0]))===+oldMap.get(r.s).low&&sum(r.y.map(v=>v[1]))===+oldMap.get(r.s).high),"old pooled rows");
const traits=JSON.parse(raw.jdf).full.scaled,matched=rows.filter(r=>traits[r.s]);assert(Object.keys(traits).length===29,"JDF29");
const audit={draws:0,margin_checks:0,mass_error:0,variance_error:0,toy_error:0,weight_invariance:0};
let seed=0x713afe03;function rng(){seed=(seed+0x6D2B79F5)|0;let t=seed;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296}
const lf=[0];for(let i=1;i<=10000;i++)lf.push(lf[i-1]+Math.log(i));const lc=(n,k)=>lf[n]-lf[k]-lf[n-k];
function dp(Y){
const opt=Y.map(r=>{let a=sum(r.a),b=sum(r.b),k=r.a[1]+r.b[1],lo=Math.max(0,k-b),hi=Math.min(a,k);let lp=[];for(let x=lo;x<=hi;x++)lp.push(lc(a,x)+lc(b,k-x));let mx=Math.max(...lp),p=lp.map(v=>Math.exp(v-mx)),z=sum(p);return {a,b,k,lo,hi,p:p.map(v=>v/z)}});
const T=sum(Y.map(r=>r.a[1])),n=opt.length,S=Array.from({length:n+1},()=>new Float64Array(T+1));S[n][0]=1;
for(let i=n-1;i>=0;i--){let o=opt[i];for(let j=0;j<=T;j++){let a=0;for(let x=o.lo;x<=Math.min(j,o.hi);x++)a+=o.p[x-o.lo]*S[i+1][j-x];S[i][j]=a}let mx=Math.max(...S[i]);assert(mx>0,"DP support");for(let j=0;j<=T;j++)S[i][j]/=mx}
assert(S[0][T]>0,"conditional support");
function probs(i,t){let o=opt[i],a=[];for(let x=o.lo;x<=Math.min(t,o.hi);x++){let w=o.p[x-o.lo]*S[i+1][t-x];if(w>0)a.push([x,w])}let z=sum(a.map(r=>r[1]));assert(z>0,"sampler support");let p=a.map(([x,w])=>[x,w/z]);audit.mass_error=Math.max(audit.mass_error,Math.abs(sum(p.map(x=>x[1]))-1));return p}
function draw(){let t=T;let A=[];for(let i=0;i<n;i++){let p=probs(i,t),u=rng(),x=p.at(-1)[0];for(let [v,w] of p){u-=w;if(u<=0){x=v;break}}t-=x;let o=opt[i];let r={s:Y[i].s,a:[o.a-x,x],b:[o.b-o.k+x,o.k-x]};assert(r.a.every(v=>v>=0)&&r.b.every(v=>v>=0)&&sum(r.a)===sum(Y[i].a)&&sum(r.b)===sum(Y[i].b)&&r.a[1]+r.b[1]===Y[i].a[1]+Y[i].b[1],"species margins");audit.margin_checks+=3;A.push(r)}assert(t===0&&sum(A.map(r=>r.a[1]))===T&&sum(A.map(r=>r.b[1]))===sum(Y.map(r=>r.b[1])),"column margins");audit.margin_checks+=2;audit.draws++;return A}
return {draw,probs}}
let toy=dp([{a:[1,1],b:[1,1]},{a:[1,1],b:[1,1]}]).probs(0,2);audit.toy_error=Math.max(...toy.map((p,i)=>Math.abs(p[1]-[1/18,16/18,1/18][i])));
const settings=[{id:"primary",cut:5,eff:.3,pc:0,wt:"equal",N:3999},{id:"cut1",cut:1,eff:.3,pc:0,wt:"equal",N:999},{id:"cut10",cut:10,eff:.3,pc:0,wt:"equal",N:999},{id:"raw",cut:5,eff:1,pc:0,wt:"equal",N:999},{id:"pc05",cut:5,eff:.3,pc:.5,wt:"equal",N:999},{id:"count_weights",cut:5,eff:.3,pc:0,wt:"pooled",N:999}];
function weights(Y,sc,keys){return sc.wt==="equal"?Y.map(()=>1/Y.length):Y.map(r=>sum(keys.map(k=>sum(r[k])))/sum(Y.map(r=>sum(keys.map(k=>sum(r[k]))))))}
function calcFD(Y,keys,sc,w,check=false){
let output={};for(let d of ["skeletal","PF"]){let x=Y.map(r=>d==="skeletal"?traits[r.s].slice(3,5):[traits[r.s][1]]),mu=x[0].map((_,j)=>sum(x.map((v,i)=>w[i]*v[j]))),z=x.map(v=>v.map((a,j)=>a-mu[j])),T=sum(z.map((v,i)=>w[i]*sum(v.map(a=>a*a))));if(T<1e-14)return null;output[d]={};
for(let k of keys){let p=Y.map(r=>{let lo=r[k][0]+sc.pc,hi=(r[k][1]+sc.pc)/sc.eff;return hi/(lo+hi)});let B=0,W=0;for(let h=0;h<2;h++){let m=p.map((a,i)=>w[i]*(h?a:1-a)),v=sum(m);if(v===0)continue;let cen=mu.map((_,j)=>sum(z.map((a,i)=>m[i]*a[j]))/v);B+=v*sum(cen.map(a=>a*a));if(check)W+=sum(z.map((a,i)=>m[i]*sum(a.map((q,j)=>(q-cen[j])**2))))}if(check)audit.variance_error=Math.max(audit.variance_error,Math.abs(B+W-T));output[d][k]=B/T}}
let D=Object.fromEntries(keys.map(k=>[k,output.skeletal[k]-output.PF[k]]));return {...output,D}
}
function quant(a,obs){let v=a.slice().sort((a,b)=>a-b),q=p=>{let j=(v.length-1)*p,i=Math.floor(j);return v[i]+(v[Math.min(i+1,v.length-1)]-v[i])*(j-i)},m=mean(v);return {mean:m,q025:q(.025),q975:q(.975),excess:obs-m,outside:obs<q(.025)||obs>q(.975),upper_tail:(1+v.filter(x=>x>=obs-1e-12).length)/(v.length+1),lower_tail:(1+v.filter(x=>x<=obs+1e-12).length)/(v.length+1)}}
const pairs=[[0,1],[0,2],[1,2],[0,3]],results=[],tri=[];
for(let sc of settings){
let A=matched.filter(r=>[0,1,2].every(i=>sum(r.y[i])>=sc.cut)).map(r=>({s:r.s,TF_low:r.y[0],VZ_low:r.y[1],IG_low:r.y[2]}));let keys=contexts.slice(0,3);
tri.push({setting:sc.id,n:A.length,species:A.map(r=>r.s),support:A.length>=5,captures:keys.map(k=>sum(A.map(r=>sum(r[k])))),FD:A.length>=2?calcFD(A,keys,sc,weights(A,sc,keys),true):null});
for(let [i,j] of pairs){let Y=matched.filter(r=>sum(r.y[i])>=sc.cut&&sum(r.y[j])>=sc.cut).map(r=>({s:r.s,a:r.y[i],b:r.y[j]}));let r={setting:sc.id,first:contexts[i],second:contexts[j],n:Y.length,species:Y.map(r=>r.s),captures:[sum(Y.map(r=>sum(r.a))),sum(Y.map(r=>sum(r.b)))],support:Y.length>=5};if(Y.length<2){results.push({...r,status:"STOP"});continue}let w=weights(Y,sc,["a","b"]),O=calcFD(Y,["a","b"],sc,w,true);if(!O){results.push({...r,status:"STOP_ZERO_VARIANCE"});continue}
const contrast=O=>Object.fromEntries(["skeletal","PF","D"].map(k=>[k,O[k].b-O[k].a]));let obs=contrast(O),dist=dp(Y),nul={skeletal:[],PF:[],D:[]};for(let n=0;n<sc.N;n++){let y=dist.draw(),ww=weights(y,sc,["a","b"]);audit.weight_invariance=Math.max(audit.weight_invariance,...ww.map((v,i)=>Math.abs(v-w[i])));let c=contrast(calcFD(y,["a","b"],sc,w));for(let k in nul)nul[k].push(c[k])}
let loo=[];if(sc.id==="primary")for(let x of Y){let y=Y.filter(r=>r!==x);if(y.length<2)continue;let f=calcFD(y,["a","b"],sc,weights(y,sc,["a","b"]));if(f)loo.push({omitted:x.s,contrast:contrast(f)})}
results.push({...r,observed:O,contrast:obs,reference:Object.fromEntries(Object.keys(nul).map(k=>[k,quant(nul[k],obs[k])])),loo})}}
assert(audit.toy_error<1e-10&&audit.mass_error<1e-10&&audit.variance_error<1e-9&&audit.weight_invariance<1e-12,"numerics");
return {status:"RECOVERED_WITHIN_CAMPAIGN_HABITAT_DIAGNOSTIC_NO_STRUCTURE_ADMISSION",source:{labels:rows.length,paired_counts:totals,paired_total:sum(totals.map(sum)),unpaired_flooded_high_U:[sum(rows.map(r=>r.flooded_high_U[0])),sum(rows.map(r=>r.flooded_high_U[1]))],old_exact_matches:exact.length,unmatched_ann:rows.filter(r=>!oldMap.has(r.s)).map(r=>r.s),unmatched_old:old.filter(r=>!rows.some(x=>x.s===r.source_species)).map(r=>r.source_species),literal_JDF_taxa:matched.map(r=>r.s)},settings,tri,results,audit,notes:"One archived Amanã campaign. No measured local canopy or site-stratum table, no inference of true height or causal structure; no stacking with pooled survey, no promotion."}}
console.log(JSON.stringify(run(raw),null,2));
