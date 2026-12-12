// Frozen 2026-12-12 additive plug-in reference; no causal or calibrated inferential claims.
const {execFileSync}=require('child_process');
const refs=[
  {
    "ref": "2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645",
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv"
  },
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
  }
];
const run=function run(src){
 const mean=a=>a.reduce((s,x)=>s+x,0)/a.length,sum=a=>a.reduce((s,x)=>s+x,0),sig=z=>1/(1+Math.exp(-z)),logit=q=>Math.log(q/(1-q)),unique=a=>[...new Set(a)],group=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 let checkN=0,maxError=0;function check(a,b,tol=1e-8){let e=Math.abs(a-b);checkN++;maxError=Math.max(maxError,e);if(!(e<tol))throw Error("check "+a+" "+b)}
 const [head,...lines]=src[0].trim().split(/\r?\n/).map(l=>l.split(","));let raw=lines.map(l=>{if(l.length!==head.length)throw Error("csv");let r=Object.fromEntries(head.map((k,i)=>[k,l[i]]));for(let k of ["records","high","low","effort_ratio"])r[k]=r[k]===""?NaN:+r[k];r.panel=r.forest+"@"+r.condition;return r});if(raw.length!==594)throw Error("archive count");const traits=JSON.parse(src[1]).full.scaled;
 function design(rows){let sp=new Map(unique(rows.map(r=>r.species)).map((s,i)=>[s,i+1])),pa=new Map(unique(rows.map(r=>r.panel)).map((s,i)=>[s,i+1+sp.size]));return {sp,pa,d:1+sp.size+pa.size,cols:rows.map(r=>[0,sp.get(r.species),pa.get(r.panel)])}}
 function matrix(d){return Array.from({length:d},()=>new Float64Array(d))}
 function chol(A){let d=A.length,L=matrix(d);for(let i=0;i<d;i++)for(let j=0;j<=i;j++){let z=A[i][j];for(let k=0;k<j;k++)z-=L[i][k]*L[j][k];if(i===j){if(!(z>0))throw Error("not SPD");L[i][j]=Math.sqrt(z)}else L[i][j]=z/L[j][j]}return L}
 function solve(L,b){let d=L.length,y=new Float64Array(d),x=new Float64Array(d);for(let i=0;i<d;i++){let z=b[i];for(let k=0;k<i;k++)z-=L[i][k]*y[k];y[i]=z/L[i][i]}for(let i=d-1;i>=0;i--){let z=y[i];for(let k=i+1;k<d;k++)z-=L[k][i]*x[k];x[i]=z/L[i][i]}return x}
 function normal(D,weights){let A=matrix(D.d);for(let j=1;j<D.d;j++)A[j][j]=1;for(let i=0;i<D.cols.length;i++)for(let j of D.cols[i])for(let k of D.cols[i])A[j][k]+=weights[i];return A}
 function fitLogit(rows,cap){let D=design(rows),n=rows.map(r=>cap?Math.min(r.records,30):r.records),p=rows.map(r=>r.high/r.records),off=rows.map(r=>Math.log(r.effort_ratio)),b=new Float64Array(D.d);
 let evalFit=(bb,need)=>{let w=[],g=new Float64Array(D.d),loss=0;for(let j=1;j<D.d;j++){loss+=.5*bb[j]**2;g[j]-=bb[j]}let prob=[];for(let i=0;i<rows.length;i++){let z=off[i]+sum(D.cols[i].map(j=>bb[j])),pr=sig(z);prob.push(pr);loss+=n[i]*(Math.max(z,0)+Math.log1p(Math.exp(-Math.abs(z)))-p[i]*z);if(need){w.push(n[i]*pr*(1-pr));for(let j of D.cols[i])g[j]+=n[i]*(p[i]-pr)}}return {loss,g,w,prob}};
 let iter=0;for(;iter<100;iter++){let e=evalFit(b,true);if(Math.max(...Array.from(e.g,Math.abs))<1e-7)break;let step=solve(chol(normal(D,e.w)),e.g),ok=false;for(let k=0;k<25;k++){let s=2**-k,next=b.map((z,j)=>z+s*step[j]);if(evalFit(next,false).loss<=e.loss+1e-9){b=next;ok=true;break}}if(!ok)throw Error("line search")}
 let e=evalFit(b,true),gradient=Math.max(...Array.from(e.g,Math.abs));if(gradient>1e-5)throw Error("logit convergence "+gradient);return {prob:e.prob,iterations:iter,gradient,loss:e.loss}}
 function rng(seed){let a=seed>>>0;return ()=>{a=(a+0x6D2B79F5)>>>0;let t=a;t=Math.imul(t^t>>>15,t|1);t^=t+Math.imul(t^t>>>7,t|61);return ((t^t>>>14)>>>0)/4294967296}}
 function gamma(a,U){if(a<1)return gamma(a+1,U)*Math.pow(Math.max(U(),1e-15),1/a);let d=a-1/3,c=1/Math.sqrt(9*d);for(;;){let x=Math.sqrt(-2*Math.log(Math.max(U(),1e-15)))*Math.cos(2*Math.PI*U()),v=(1+c*x)**3;if(v<=0)continue;let u=U();if(u<1-.0331*x**4||Math.log(Math.max(u,1e-15))<.5*x*x+d*(1-v+Math.log(v)))return d*v}}
 function draw(n,p,rho,U){if(rho>0){let k=1/rho-1,a=gamma(p*k,U),b=gamma((1-p)*k,U);p=a/(a+b)}let h=0;for(let j=0;j<n;j++)h+=+(U()<p);return h}
 function yOf(r,h){let n=Math.min(r.records,30);return Math.log((n*h/r.records+.5)/(n*(r.records-h)/r.records+.5)/r.effort_ratio)}
 function stats(a){let sorted=a.slice().sort((x,y)=>x-y),q=p=>sorted[Math.floor(p*(a.length-1))];return {mean:mean(a),q025:q(.025),median:q(.5),q975:q(.975)}}
 function execute(cut,ledger){
 let rows=raw.filter(r=>r.method==="capture"&&r.records>=cut&&r.tree_match==="True"&&r.forest!=="PedrasGrandes"&&Number.isInteger(r.high)&&Number.isInteger(r.low)&&r.high>=0&&r.low>=0&&r.high+r.low===r.records&&r.effort_ratio>0);let counts=group(rows,r=>r.panel);rows=rows.filter(r=>counts.get(r.panel).length>=2);if(cut===5&&rows.length!==231)throw Error("eligibility");
 const lookup=new Map(rows.map((r,i)=>[r.panel+"|"+r.species,i]));let frozen=ledger.matched,rosters=frozen.map(r=>{let ix=r.roster.map(s=>lookup.get(r.panel+"|"+s));if(ix.some(i=>i===undefined))throw Error("roster join");let t=r.roster.map(s=>traits[s]);let X=[[3,4],[1]].map(ks=>ks.map(k=>{let x=t.map(a=>a[k]),m=mean(x);return x.map(z=>z-m)}));let V=X.map(xs=>sum(xs.map(x=>mean(x.map(z=>z*z)))));return {forest:r.forest,panel:r.panel,ix,X,V,obs:r.obs,pred:r.pred.M1,target_q:r.target_q,m1_q:r.m1_q}});
 let needed=unique(rosters.flatMap(r=>r.ix)),weights=new Map;
 for(let [forest,ids] of group(needed,i=>rows[i].forest)){let ti=rows.map((_,i)=>i).filter(i=>rows[i].forest!==forest),train=ti.map(i=>rows[i]),D=design(train),L=chol(normal(D,train.map(()=>1)));for(let i of ids){let sp=D.sp.get(rows[i].species);if(sp===undefined||unique(train.filter(r=>r.species===rows[i].species).map(r=>r.forest)).length<2)throw Error("donor");let b=new Float64Array(D.d);b[0]=1;b[sp]=1;let x=solve(L,b),w=D.cols.map(cols=>sum(cols.map(j=>x[j])));check(sum(w),1);weights.set(i,{ti,w})}}
 function predict(y){let p=new Float64Array(rows.length);for(let [i,o] of weights){let a=0;for(let j=0;j<o.ti.length;j++)a+=o.w[j]*y[o.ti[j]];p[i]=a}return p}
 let forestGroups=group(rosters,r=>r.forest),rosterWeights=new Map;for(let rr of forestGroups.values()){let pp=group(rr,r=>r.panel);for(let pr of pp.values())for(let r of pr)rosterWeights.set(r,1/forestGroups.size/pp.size/pr.length)}
 function geom(r,q){let m=mean(q),v=mean(q.map(z=>(z-m)**2)),R=v/(m*(1-m));let F=r.X.map((xs,k)=>sum(xs.map(x=>mean(x.map((z,i)=>z*(q[i]-m)))**2))/(m*(1-m)*r.V[k]));return [R,...F]}
 function remap(a,b){let order=a.map((_,i)=>i).sort((i,j)=>a[i]-a[j]||i-j),sorted=b.slice().sort((x,y)=>x-y),out=a.slice();for(let i=0;i<order.length;i++)out[order[i]]=sorted[i];return out}
 const keys=["R_excess","digit_signed","pf_signed","digit_mae","pf_mae","digit_dist_gain","pf_dist_gain","logit_mse","R_obs","R_pred"];
 function assess(y,p,verify=false){let out=Array(keys.length).fill(0);for(let r of rosters){let a=r.ix.map(i=>sig(y[i])),b=r.ix.map(i=>sig(p[i])),A=geom(r,a),B=geom(r,b),D=geom(r,remap(b,a));if(verify){for(let j=0;j<a.length;j++){check(a[j],r.target_q[j]);check(b[j],r.m1_q[j])}check(A[1],r.obs.digit);check(A[2],r.obs.pf);check(B[1],r.pred.digit);check(B[2],r.pred.pf)}let d=Math.abs(A[1]-B[1]),f=Math.abs(A[2]-B[2]);let v=[A[0]-B[0],A[1]-B[1],A[2]-B[2],d,f,d-Math.abs(A[1]-D[1]),f-Math.abs(A[2]-D[2]),mean(r.ix.map(i=>(y[i]-p[i])**2)),A[0],B[0]];let w=rosterWeights.get(r);for(let i=0;i<v.length;i++)out[i]+=v[i]*w}return Object.fromEntries(keys.map((k,i)=>[k,out[i]]))}
 let y=rows.map(r=>yOf(r,r.high)),observed=assess(y,predict(y),true),arms={};if(cut===5){check(observed.digit_mae,.07807890207880275);check(observed.pf_mae,.09009773368497663)}
 for(let cap of [false,true]){let fit=fitLogit(rows,cap);for(let rho of [0,.02,.05]){let U=rng(20261212+cut*1000+(cap?100:0)+Math.round(rho*100)),sim=Array.from({length:499},()=>{let y=rows.map((r,i)=>yOf(r,draw(r.records,fit.prob[i],rho,U)));return assess(y,predict(y))});let summary={};for(let k of keys){let a=sim.map(x=>x[k]),s=stats(a);summary[k]={...s,upper_tail:(1+a.filter(x=>x>=observed[k]).length)/(a.length+1)}}arms[(cap?"cap30":"full")+"_rho"+rho]={fit:{iterations:fit.iterations,gradient:fit.gradient,loss:fit.loss},summary}}}
 return {rows:rows.length,forests:forestGroups.size,rosters:rosters.length,unique_targets:needed.length,observed,arms}
 }
 return {replicates:499,results:{capture5:execute(5,JSON.parse(src[2])),capture10:execute(10,JSON.parse(src[3]))},checks:checkN,maxError}
};
const src=refs.map(x=>execFileSync('git',['show',x.ref+':'+x.path],{encoding:'utf8',maxBuffer:4194304}));
console.log(JSON.stringify({sources:refs,...run(src)},null,2));
