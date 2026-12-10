function verify(c,r){
const avg=a=>a.reduce((s,x)=>s+x,0)/a.length, dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), sg=x=>Math.abs(x)<1e-12?0:Math.sign(x),logistic=x=>x>=0?1/(1+Math.exp(-x)):Math.exp(x)/(1+Math.exp(x)),softplus=x=>Math.max(0,x)+Math.log1p(Math.exp(-Math.abs(x))),lf=[0];
function lc(n,k){while(lf.length<=n)lf.push(lf[lf.length-1]+Math.log(lf.length));return lf[n]-lf[k]-lf[n-k]}
let audit={checks:0,maxError:0,maxIndependentNLL:0,maxIndependentMoment:0,panels:0,predictions:0,strictFitCount:0};
function ck(x,y,tol=1e-8){let d=Math.abs(x-y);if(!Number.isFinite(d)||d>tol)throw Error("readback "+JSON.stringify({x,y,d}));audit.checks++;audit.maxError=Math.max(audit.maxError,d)}
function con(a,b,K){let out=new Float64Array(Math.min(K,a.length+b.length-2)+1);for(let i=0;i<a.length;i++)if(a[i]>0)for(let j=0;j<b.length&&i+j<=K;j++)out[i+j]+=a[i]*b[j];return out}
function independent(rows,eta){
let N=rows.reduce((s,r)=>s+r.n,0),U=rows.reduce((s,r)=>s+r.k,0),flip=U>N/2,K=flip?N-U:U,sgn=flip?-1:1,e=eta.map(x=>x*sgn);
let lo=-80-Math.max(...e),hi=80-Math.min(...e);for(let i=0;i<100;i++){let m=(lo+hi)/2,v=rows.reduce((s,r,j)=>s+r.n*logistic(e[j]+m),0);if(v>K)hi=m;else lo=m}let m=(lo+hi)/2;
let pmf=rows.map((r,i)=>{let z=e[i]+m;return Float64Array.from({length:Math.min(r.n,K)+1},(_,j)=>Math.exp(lc(r.n,j)+j*z-r.n*softplus(z)))});
let all=pmf.reduce((a,b)=>con(a,b,K),new Float64Array([1])),Z=all[K];if(!(Z>0))throw Error("independent underflow");
let logobs=rows.reduce((s,r,i)=>{let k=flip?r.n-r.k:r.k,z=e[i]+m;return s+lc(r.n,k)+k*z-r.n*softplus(z)},0);
let expected=pmf.map((p,i)=>{let others=pmf.filter((_,j)=>j!==i).reduce((a,b)=>con(a,b,K),new Float64Array([1]));let v=0;for(let j=0;j<p.length;j++)if(K-j<others.length)v+=j*p[j]*others[K-j]/Z;return flip?rows[i].n-v:v});
return {nll:(Math.log(Z)-logobs)/N,expected};}
const summaries=[];
for(let a of r.arms){let b=c.arms.find(q=>JSON.stringify(q.settings)===JSON.stringify(a.settings));if(!b)throw Error("arm");if(b.modes.strict.pass)throw Error("unexpected strict");if(a.status==="support_stop"){if(b.modes.forest.pass)throw Error("support mismatch");continue}if(!b.modes.forest.pass)throw Error("gate");
let map=new Map(b.panels.map(p=>[p.id,p]));let by={};const models={N:[],W:[0],D:[0,1],F:[0,2],B:[0,1,2]};
for(let p of a.pred){audit.panels++;let raw=map.get(p.id);if(!raw||raw.forest!==p.forest||p.species.length!==raw.rows.length)throw Error("panel identity");let fold=b.modes.forest.folds.find(f=>f.forest===p.forest);if(!fold?.ok||fold.trainPanels.some(q=>map.get(q.id).forest===p.forest))throw Error("leak");raw.rows.forEach((x,i)=>{if(x.species!==p.species[i])throw Error("species");ck(x.n,p.counts[i].n);ck(x.k,p.counts[i].k);ck(x.e,p.counts[i].e)});
for(let [name,cols] of Object.entries(models)){let q=p.scores[name];audit.predictions++;let eta=name==="N"?raw.rows.map(()=>0):(()=>{let f=a.fits.find(f=>f.forest===p.forest&&f.name===name),mean=cols.map(j=>avg(raw.rows.map(r=>r.x[j])));if(!f)throw Error("fit");return raw.rows.map(r=>dot(cols.map((j,k)=>(r.x[j]-mean[k])/f.sc[k]),f.beta))})();eta.forEach((v,i)=>ck(v,q.eta[i]));let check=independent(raw.rows,eta);ck(check.nll,q.nll);audit.maxIndependentNLL=Math.max(audit.maxIndependentNLL,Math.abs(check.nll-q.nll));check.expected.forEach((x,i)=>{ck(x,q.expected[i]);audit.maxIndependentMoment=Math.max(audit.maxIndependentMoment,Math.abs(x-q.expected[i]))});ck(q.expected.reduce((s,x)=>s+x,0),q.U);let rank=[];for(let i=0;i<raw.rows.length;i++)for(let j=i+1;j<raw.rows.length;j++){let x=raw.rows[i],y=raw.rows[j],d=Math.log((x.k+.5)/(x.n-x.k+.5))-Math.log((y.k+.5)/(y.n-y.k+.5));rank.push((1+sg(d)*sg(eta[i]-eta[j]))/2)}ck(avg(rank),q.rank);ck(avg(raw.rows.map((x,i)=>Math.abs(q.expected[i]/x.n-x.k/x.n))),q.upperFractionMAE);}}
for(let p of a.pred){(by[p.forest]??=[]).push(p)}let forests=Object.keys(by),m={};for(let n of Object.keys(models)){m[n]={};for(let metric of ["nll","rank","upperFractionMAE"]){m[n][metric]=avg(forests.map(f=>avg(by[f].map(p=>p.scores[n][metric]))));ck(m[n][metric],a.means[n][metric])}}
let rankDiagnostics={};for(let [x,y] of [["W","D"],["F","B"],["W","F"],["D","B"]]){let d=forests.map(f=>avg(by[f].map(p=>p.scores[y].rank-p.scores[x].rank))),gain=avg(d),minDelete=Math.min(...d.map((_,i)=>avg(d.filter((_,j)=>i!==j))));rankDiagnostics[x+"_"+y]={gain,wins:d.filter(v=>v>1e-12).length,forests:d.length,minDelete};ck(gain,a.contrasts[x+"_"+y].rankGain);let z=forests.map(f=>avg(by[f].map(p=>p.scores[x].nll-p.scores[y].nll)));ck(avg(z),a.contrasts[x+"_"+y].gain);ck(Math.min(...z.map((_,i)=>avg(z.filter((_,j)=>i!==j)))),a.contrasts[x+"_"+y].minDelete)}
summaries.push({settings:a.settings,means:m,rankDiagnostics});
}
return {audit,summaries};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(verify(...process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,'utf8'))))));}
module.exports=verify;
