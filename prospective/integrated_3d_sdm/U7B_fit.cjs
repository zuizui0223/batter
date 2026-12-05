// node prospective/integrated_3d_sdm/U7B_fit.cjs from repo root
const fs=require('fs'),crypto=require('crypto');
const pins={
  "wing": [
    "prospective/macro_community_fd/wing_call_transfer/outputs/macro_foraging_wings/species.csv",
    "5799ff9d0e37a71eeccc932526c839be2c890889"
  ],
  "call": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/traits.csv",
    "4918c802c8eced5472e6e6bf791ee597abd6973f"
  ],
  "jdf": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json",
    "b55265000636c27c0385b86e3c3805ff57fc660c"
  ],
  "silva": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/silva2020_table1.csv",
    "1cba7712b62498f22224387cc2a187feda1263c4"
  ]
};
let raw={};for(const [k,[p,h]] of Object.entries(pins)){const b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==h)throw Error('pin '+k);raw[k]=b.toString('utf8');}
function run(raw){
const sum=a=>a.reduce((s,v)=>s+v,0),avg=a=>sum(a)/a.length,assert=(c,m)=>{if(!c)throw Error(m)};
function csv(s){let [h,...r]=s.trim().split(/\r?\n/).map(l=>l.split(","));return r.map(a=>{assert(a.length===h.length,"CSV");return Object.fromEntries(h.map((k,i)=>[k,a[i]]))})}
function standard(rows,key,cols){let t=rows.filter(r=>cols.every(k=>+r[k]>0)),m=cols.map(k=>avg(t.map(r=>Math.log(+r[k])))),sd=cols.map((k,j)=>Math.sqrt(avg(t.map(r=>(Math.log(+r[k])-m[j])**2))));let a=new Map();for(let r of t){assert(!a.has(r[key]),"trait dup");a.set(r[key],cols.map((k,j)=>(Math.log(+r[k])-m[j])/sd[j]))}return a}
let domains={wing:standard(csv(raw.wing),"id",["AR","WL_N_m2"]),skeletal:new Map(Object.entries(JSON.parse(raw.jdf).full.scaled).map(([k,v])=>[k,[v[3],v[4]]])),acoustic:standard(csv(raw.call),"species",["PF"])},keys=Object.keys(domains);
let src=csv(raw.silva),rows=src.map(r=>({s:r.species,cf:["u","lm","um","sc"].map(k=>+r["cf_"+k]),f:["u","lm","um","sc"].map(k=>+r["f_"+k]),printed:[+r.cf_total,+r.f_total]}));for(let r of rows)assert([...r.cf,...r.f].every(x=>Number.isInteger(x)&&x>=0),"counts");
let bad=rows.filter(r=>sum(r.cf)!==r.printed[0]||sum(r.f)!==r.printed[1]);rows=rows.filter(r=>!bad.includes(r));assert(rows.length===45&&sum(rows.map(r=>sum(r.cf)))===1279&&sum(rows.map(r=>sum(r.f)))===1741,"row census");
let audit={draws:0,margin_checks:0,coarse_invariance:0,fd_decomposition:0,nested_error:0,dp_toy_error:0,sampler_mass_error:0,dp_observed_support:0};
let seed=0x73af60b5;function rng(){seed=(seed+0x6D2B79F5)|0;let t=seed;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296}
let lf=[0];for(let i=1;i<=10000;i++)lf.push(lf[i-1]+Math.log(i));const lc=(n,k)=>lf[n]-lf[k]-lf[n-k];
function distribution(Y,band){
let opts=Y.map(r=>{let a=sum(band.map(j=>r.cf[j])),b=sum(band.map(j=>r.f[j])),k=r.cf[band[1]]+r.f[band[1]],lo=Math.max(0,k-b),hi=Math.min(a,k),logs=[];for(let x=lo;x<=hi;x++)logs.push(lc(a,x)+lc(b,k-x));let mx=Math.max(...logs),e=logs.map(v=>Math.exp(v-mx)),z=sum(e);return {a,b,k,lo,hi,p:e.map(x=>x/z)}}),target=sum(Y.map(r=>r.cf[band[1]])),n=opts.length;
let suffix=Array.from({length:n+1},()=>new Float64Array(target+1));suffix[n][0]=1;
for(let i=n-1;i>=0;i--){let o=opts[i],v=suffix[i],nx=suffix[i+1];for(let j=0;j<=target;j++){let lo=o.lo,hi=Math.min(o.hi,j),z=0;for(let x=lo;x<=hi;x++)z+=o.p[x-o.lo]*nx[j-x];v[j]=z}let mx=0;for(let z of v)mx=Math.max(mx,z);assert(mx>0,"DP empty");for(let j=0;j<=target;j++)v[j]/=mx}
assert(suffix[0][target]>0,"observed margin infeasible");audit.dp_observed_support++;
function probs(i,remain){let o=opts[i],nx=suffix[i+1],a=[];for(let x=o.lo;x<=Math.min(o.hi,remain);x++){let w=o.p[x-o.lo]*nx[remain-x];if(w>0)a.push([x,w])}let z=sum(a.map(x=>x[1]));assert(z>0,"sampling support");let p=a.map(([x,w])=>[x,w/z]);audit.sampler_mass_error=Math.max(audit.sampler_mass_error,Math.abs(sum(p.map(x=>x[1]))-1));return p}
function draw(){let remain=target,v=[];for(let i=0;i<n;i++){let p=probs(i,remain),u=rng(),a=p.at(-1)[0];for(let [x,w] of p){u-=w;if(u<=0){a=x;break}}v.push(a);remain-=a}assert(remain===0,"condition sum");return v}
return {opts,target,probs,draw}
}
let toy=[{cf:[1,1,0,0],f:[1,1,0,0]},{cf:[1,1,0,0],f:[1,1,0,0]}],toyD=distribution(toy,[0,1]),tp=toyD.probs(0,2),expected=[1/18,16/18,1/18];assert(tp.length===3,"toy");audit.dp_toy_error=Math.max(...tp.map(([x,p],i)=>Math.abs(p-expected[i])));
function nullDraw(Y,dists){let ans=Y.map(r=>({s:r.s,cf:[0,0,0,0],f:[0,0,0,0]}));for(let h=0;h<2;h++){let [a,b]=h===0?[0,1]:[2,3],D=dists[h],xs=D.draw();for(let i=0;i<Y.length;i++){let o=D.opts[i],x=xs[i];ans[i].cf[a]=o.a-x;ans[i].cf[b]=x;ans[i].f[a]=o.b-o.k+x;ans[i].f[b]=o.k-x;assert(ans[i].cf[a]>=0&&ans[i].f[a]>=0&&ans[i].f[b]>=0&&sum([ans[i].cf[a],ans[i].cf[b]])===o.a&&sum([ans[i].f[a],ans[i].f[b]])===o.b&&ans[i].cf[b]+ans[i].f[b]===o.k,"species margins");audit.margin_checks+=3}for(let c of ["cf","f"])for(let j of [a,b]){assert(sum(ans.map(r=>r[c][j]))===sum(Y.map(r=>r[c][j])),"fine margin");audit.margin_checks++}}audit.draws++;return ans}
function metric(Y,domain,sc){let x=Y.map(r=>domain.get(r.s)),n=Y.length,w=sc.wt==="count"?Y.map(r=>(sum(r.cf)+sum(r.f))/sum(Y.map(v=>sum(v.cf)+sum(v.f)))):Y.map(()=>1/n),d=x[0].length,mu=Array.from({length:d},(_,j)=>sum(x.map((v,i)=>w[i]*v[j]))),z=x.map(v=>v.map((a,j)=>a-mu[j])),T=sum(z.map((v,i)=>w[i]*sum(v.map(a=>a*a))));if(T<=1e-14)return null;
function fd(Y,c,gs,check=false){let B=0,W=0,P=0;for(let g of gs){let m=Y.map((r,i)=>w[i]*(sum(g.map(k=>r[c][k]))+g.length*sc.pc)/(sum(r[c])+4*sc.pc)),p=sum(m);P+=p;if(!p)continue;let a=Array.from({length:d},(_,j)=>sum(m.map((v,i)=>v*z[i][j]))/p);B+=p*sum(a.map(v=>v*v));if(check)W+=sum(z.map((v,i)=>m[i]*sum(v.map((q,j)=>(q-a[j])**2))))}if(check)audit.fd_decomposition=Math.max(audit.fd_decomposition,Math.abs(B+W-T),Math.abs(P-1));return B/T}
function calc(Y,check=false){let r={};for(let c of ["cf","f"]){let coarse=fd(Y,c,[[0,1],[2,3]],check),full=fd(Y,c,[[0],[1],[2],[3]],check);audit.nested_error=Math.max(audit.nested_error,Math.max(0,coarse-full));r[c]={coarse,full,delta:full-coarse};if(check){let alt=fd(Y,c,[[0],[1,2,3]],true);r[c].alt_coarse=alt;r[c].alt_delta=full-alt}}r.contrast=r.f.delta-r.cf.delta;if(check)r.alt_contrast=r.f.alt_delta-r.cf.alt_delta;return r}
return {calc,T}}
function summarize(a,obs){let v=a.slice().sort((a,b)=>a-b),q=p=>{let j=(v.length-1)*p,i=Math.floor(j);return v[i]+(v[Math.min(v.length-1,i+1)]-v[i])*(j-i)},m=avg(v);return {mean:m,q025:q(.025),q975:q(.975),observed_minus_mean:obs-m,above:obs>q(.975),below:obs<q(.025),upper_tail_fraction:(1+v.filter(x=>x>=obs-1e-12).length)/(1+v.length),lower_tail_fraction:(1+v.filter(x=>x<=obs+1e-12).length)/(1+v.length)}}
let settings=[{id:"primary",cut:5,wt:"equal",pc:0,strict:false,N:3999},{id:"cut1",cut:1,wt:"equal",pc:0,strict:false,N:999},{id:"cut10",cut:10,wt:"equal",pc:0,strict:false,N:999},{id:"pc05",cut:5,wt:"equal",pc:.5,strict:false,N:999},{id:"pooled_count_weights",cut:5,wt:"count",pc:0,strict:false,N:999},{id:"all_cells_positive",cut:5,wt:"equal",pc:0,strict:true,N:999}],results=[];
for(let sc of settings){let elig=rows.filter(r=>sum(r.cf)>=sc.cut&&sum(r.f)>=sc.cut&&(!sc.strict||[...r.cf,...r.f].every(x=>x>0)));for(let roster of [...keys,"all_domains"]){let dkeys=roster==="all_domains"?keys:[roster],Y=elig.filter(r=>dkeys.every(d=>domains[d].has(r.s))),coverage={eligible:elig.length,n:Y.length,species:Y.map(r=>r.s),cf:sum(Y.map(r=>sum(r.cf))),f:sum(Y.map(r=>sum(r.f))),sparse:Y.length<=3};if(Y.length<2){results.push({setting:sc.id,roster,coverage,status:"STOP"});continue}let ms=Object.fromEntries(dkeys.map(d=>[d,metric(Y,domains[d],sc)]));if(dkeys.some(d=>!ms[d])){results.push({setting:sc.id,roster,coverage,status:"STOP"});continue}let obs=Object.fromEntries(dkeys.map(d=>[d,ms[d].calc(Y,true)])),nulls=Object.fromEntries(dkeys.map(d=>[d,[]])),joint=[],jointObs=roster==="all_domains"?(obs.wing.contrast+obs.skeletal.contrast)/2-obs.acoustic.contrast:null,D=[distribution(Y,[0,1]),distribution(Y,[2,3])];for(let i=0;i<sc.N;i++){let y=nullDraw(Y,D),v={};for(let d of dkeys){let a=ms[d].calc(y);for(let c of ["cf","f"])audit.coarse_invariance=Math.max(audit.coarse_invariance,Math.abs(a[c].coarse-obs[d][c].coarse));v[d]=a.contrast;nulls[d].push(a.contrast)}if(roster==="all_domains")joint.push((v.wing+v.skeletal)/2-v.acoustic)}let result={setting:sc.id,roster,coverage,observed:obs,reference:Object.fromEntries(dkeys.map(d=>[d,summarize(nulls[d],obs[d].contrast)])),joint:joint.length?{observed:jointObs,...summarize(joint,jointObs)}:null};if(sc.id==="primary"){let loo=[];for(let r of Y){let z=Y.filter(x=>x!==r);if(z.length<2)continue;let m=Object.fromEntries(dkeys.map(d=>[d,metric(z,domains[d],sc)]));if(dkeys.some(d=>!m[d]))continue;let c=Object.fromEntries(dkeys.map(d=>[d,m[d].calc(z).contrast]));loo.push({omitted:r.s,contrasts:c,joint:roster==="all_domains"?(c.wing+c.skeletal)/2-c.acoustic:null})}result.leave_one_taxon=loo}results.push(result)}}
assert(audit.coarse_invariance<1e-10&&audit.fd_decomposition<1e-9&&audit.nested_error<1e-10&&audit.dp_toy_error<1e-10&&audit.sampler_mass_error<1e-10,"audit");
return {status:"MATCHED_ROSTER_CONDITIONAL_CAPTURE_DIAGNOSTIC",source:{valid:rows.length,cf:sum(rows.map(r=>sum(r.cf))),f:sum(rows.map(r=>sum(r.f))),rejected:bad.map(r=>r.s)},settings,results,audit,notes:"One pooled original campaign. Exact conditional reference allows common condition-layer odds offsets, not species-specific detection differences. No true height FD, habitat causation, independent site replication or atlas."}}
console.log(JSON.stringify(run(raw),null,2));
