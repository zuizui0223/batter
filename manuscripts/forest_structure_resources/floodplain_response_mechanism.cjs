const {execFileSync}=require('child_process'),crypto=require('crypto');
const sources=[{"ref":"196dc9992a2713198b5ca1a3dbf0061f667334a9","path":"manuscripts/forest_structure_resources/MADRE_SELVA_2012_ANNEX6_20261210.json","blob":"1a28e1ac041d6486867d5efdd13ff13da53b65a3"},{"ref":"8869f08aeb3678d6d4211374e05fa79b73d92bd1","path":"prospective/macro_community_fd/wing_call_transfer/integrated_layer_transfer/amana_annex.csv","blob":"f811a9af40d67e0591230e7d7ec2a07db9a50a94"},{"ref":"50abe0b83f40e0764d2b56495cc23fa721392467","path":"manuscripts/forest_structure_resources/MADRE_SELVA_2012_READBACK_AND_AMANA_MATCH_20261210.json","blob":"83a31983f8b08d5f26710011f7645d508b529b72"}];
const run=function run(src){
const assert=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce((s,x)=>s+x,0),names=["Artibeus planirostris","Carollia perspicillata"],A=JSON.parse(src[0]),[h,...rows]=src[1].trim().split(/\r?\n/).map(s=>s.split(",")),AM=new Map(rows.map(r=>[r[0],Object.fromEntries(h.slice(1).map((k,i)=>[k,+r[i+1]]))])),MS=new Map(A.rows.map(r=>[r[0],r.slice(1)])),old=JSON.parse(src[2]),audit={source_checks:0,margin_checks:0,normalization_checks:0,max_normalization_error:0,identity_checks:0,max_identity_error:0};
const ck=(a,b,tol=1e-10)=>{let e=Math.abs(a-b);assert(e<=tol,"identity "+a+" "+b);audit.identity_checks++;audit.max_identity_error=Math.max(audit.max_identity_error,e)};
for(let k=1;k<=4;k++){assert(sum(A.rows.map(r=>r[k]))===A.printed_totals[k-1],"source margin");audit.source_checks++;}
function table(site,hab){
return names.map(s=>{if(site==="Madre_Selva"){let r=MS.get(s);return{species:s,n:[r[2],r[3]],f:[r[0],r[1]]};}let r=AM.get(s);return{species:s,n:[r.tf_dry_low,r.tf_dry_high],f:[r[hab+"_dry_low"],r[hab+"_dry_high"]]};});
}
const lf=[0];function lfac(n){for(let i=lf.length;i<=n;i++)lf.push(lf[i-1]+Math.log(i));return lf[n];}function lc(n,k){assert(Number.isInteger(k)&&k>=0&&k<=n,"choose");return lfac(n)-lfac(k)-lfac(n-k)}
function base(rows){
let ns=rows.map(r=>sum(r.n)),nf=rows.map(r=>sum(r.f)),K=rows.map(r=>r.n[1]+r.f[1]),H=rows[0].f[1]+rows[1].f[1],obs=rows[0].f[1],out=[];
for(let x=0;x<=nf[0];x++){let cells=[x,K[0]-x,H-x,K[1]-H+x],nn=[nf[0],ns[0],nf[1],ns[1]];if(cells.some((v,i)=>v<0||v>nn[i]))continue;assert(cells[0]+cells[1]===K[0]&&cells[2]+cells[3]===K[1]&&cells[0]+cells[2]===H,"margins");audit.margin_checks+=3;out.push({x,logw:sum(cells.map((v,i)=>lc(nn[i],v)))});}
assert(out.some(v=>v.x===obs),"obs support");return {ns,nf,K,H,obs,out};}
function dist(support,t){let logs=support.map(r=>r.logw+t*r.x),m=Math.max(...logs),v=logs.map(l=>Math.exp(l-m)),s=sum(v),p=v.map(x=>x/s),e=Math.abs(sum(p)-1);audit.normalization_checks++;audit.max_normalization_error=Math.max(audit.max_normalization_error,e);assert(e<1e-10,"normalization");return p;}
function solve(f,target,increasing){let lo=-64,hi=64;if((increasing?f(lo)>=target:f(lo)<=target))return null;if((increasing?f(hi)<=target:f(hi)>=target))return null;for(let i=0;i<100;i++){let m=(lo+hi)/2;if((increasing?f(m)<target:f(m)>target))lo=m;else hi=m;}return (lo+hi)/2;}
function fit(support,obs){
let p=dist(support,0),i=support.findIndex(r=>r.x===obs),two=sum(p.filter(v=>v<=p[i]*(1+1e-10))),above=sum(p.filter((v,j)=>support[j].x>=obs)),below=sum(p.filter((v,j)=>support[j].x<=obs)),expected=sum(p.map((v,j)=>v*support[j].x));
let mle=solve(t=>sum(dist(support,t).map((v,j)=>v*support[j].x)),obs,true);
let lower=solve(t=>sum(dist(support,t).filter((v,j)=>support[j].x>=obs)),.025,true),upper=solve(t=>sum(dist(support,t).filter((v,j)=>support[j].x<=obs)),.025,false);
if(mle!==null)ck(sum(dist(support,mle).map((v,j)=>v*support[j].x)),obs);
if(lower!==null)ck(sum(dist(support,lower).filter((v,j)=>support[j].x>=obs)),.025);
if(upper!==null)ck(sum(dist(support,upper).filter((v,j)=>support[j].x<=obs)),.025);
return {obs,support_n:support.length,range:[support[0].x,support.at(-1).x],expected,two_sided_probability_order:two,upper_tail:above,lower_tail:below,mle_log_odds_interaction:mle,equal_tail_95_log_odds:[lower,upper],observed_probability:p[i],support:support.map((r,j)=>({...r,p0:p[j]}))};
}
function contrast(rows,e,a){return rows.map(r=>{const z=x=>Math.log((x[1]+a)/(x[0]+a)),q=x=>(x[1]+a)/(x[1]+a+e*(x[0]+a));return {species:r.species,nonflooded_counts:r.n,flooded_counts:r.f,upper_rate_n:q(r.n),upper_rate_f:q(r.f),logodds_n:z(r.n)-Math.log(e),logodds_f:z(r.f)-Math.log(e),delta:z(r.f)-z(r.n)};});}
const ms=table("Madre_Selva","flooded"),mb=base(ms),mf=fit(mb.out,mb.obs);
let result={madre_selva:{table:ms,conditional:mf},comparisons:{}};
for(let hab of ["varzea","igapo"]){let am=table("Amana",hab),ab=base(am),af=fit(ab.out,ab.obs),total=ab.obs+mb.obs,co=[];for(let x of mb.out){let a=ab.out.find(r=>r.x===total-x.x);if(a)co.push({x:x.x,logw:x.logw+a.logw});}
assert(co.length>0&&co.some(r=>r.x===mb.obs),"joint feasible");
let joint=fit(co,mb.obs),modes=[];
for(let a of [0,.25,.5,1]){let A=contrast(am,.3,a),M=contrast(ms,1.5,a),deltaA=A[0].delta-A[1].delta,deltaM=M[0].delta-M[1].delta,contribA=M[0].delta-A[0].delta,contribC=-(M[1].delta-A[1].delta),diff=deltaM-deltaA;ck(diff,contribA+contribC);
let oldrow=old.comparison.find(r=>r.habitat===hab&&r.cut===5);if(hab==="varzea"&&a!==0){let z=oldrow.modes.find(r=>r.pseudo===a);ck(deltaA,z.amana);ck(deltaM,z.madre_selva);}
modes.push({pseudo:a,amana:A,madre_selva:M,gap_change_amana:deltaA,gap_change_madre_selva:deltaM,difference:diff,contribution_A:contribA,contribution_negative_C:contribC,C_absolute_share:Math.abs(contribC)/(Math.abs(contribA)+Math.abs(contribC)),interaction_ratio:Math.exp(diff),relative_catchability_bias_to_erase:Math.exp(diff)});
}result.comparisons[hab]={amana_table:am,conditional_amana:af,conditional_common_response:joint,modes};
}
return {...result,audit,limits:"Exact conditional record-level model with independent exchangeable binomial captures within pooled counts. No biological replication, detection calibration, hydrological equivalence or mechanism identified."};
};
const src=sources.map(s=>{const b=execFileSync('git',['show',s.ref+':'+s.path],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s.blob)throw Error('pin');return b.toString('utf8')});console.log(JSON.stringify({...run(src),sources},null,2));
