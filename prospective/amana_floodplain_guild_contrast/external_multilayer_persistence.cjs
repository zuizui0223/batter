// Post-score diagnostic. node external_multilayer_persistence.cjs profile.json transfer1.json transfer2.json transfer3.json
const fs=require("fs");
function persistence(prof,rows){
 const settings={primary:[5,.5],count10:[10,.5],count20:[20,.5],pseudo025:[5,.25],pseudo1:[5,1],ridge025:[5,.5],ridge4:[5,.5],reported:[5,.5],specimens2:[5,.5]};
 const sum=a=>a.reduce((s,v)=>s+v,0),avg=a=>sum(a)/a.length;
 function feat(c,e,h){let r=c.map((v,i)=>(v+h)/e[i]),p=r.map(v=>v/sum(r)),m=p[1]/2+p[2];return {M:m,W:sum(p.map((v,i)=>v*([0,.5,1][i]-m)**2))/(m*(1-m)),L:Math.log(r[2]/r[0])/Math.sqrt(2),Q:Math.log(r[0]*r[2]/(r[1]*r[1]))/Math.sqrt(6)}}
 let out=[],checks=0,maxError=0;
 function check(a,b){let e=Math.abs(a-b);checks++;maxError=Math.max(maxError,e);if(e>1e-10||!Number.isFinite(e))throw Error("replay")}
 for(let r of rows)for(let k of ["M","W","Q","L"]){let z=r.results["B_"+k];if(z.status!=="EXECUTED")continue;
 let [cut,h]=settings[r.setting],source=prof.sources[r.target],ledger=z.ledger.map(l=>{let a=source.find(x=>x.species===l.species);if(!a||!a.counts.every(c=>sum(c)>=cut))throw Error("row");check(feat(a.counts[1],a.effort[1],h)[k],l.obs);return {...l,P:feat(a.counts[0],a.effort[0],h)[k]}});
 let g=Object.values(Object.groupBy(ledger,x=>x.genus));
 let stats=m=>{let b=avg(g.map(a=>avg(a.map(v=>v[m]-v.obs))));return {mse:avg(g.map(a=>avg(a.map(v=>(v[m]-v.obs)**2)))),centered:avg(g.map(a=>avg(a.map(v=>(v[m]-v.obs-b)**2)))),mae:avg(g.map(a=>avg(a.map(v=>Math.abs(v[m]-v.obs)))))}};
 let ms=Object.fromEntries(["P",...Object.keys(z.metrics)].map(m=>[m,stats(m)]));
 for(let [m,a] of Object.entries(z.metrics)){check(ms[m].mse,a.mse);check(ms[m].centered,a.centeredMSE);check(ms[m].mae,a.mae)}
 out.push({source:r.source,target:r.target,setting:r.setting,cohort:r.cohort,endpoint:k,train:z.train,test:z.test,metrics:ms});
 }
 return {status:"post-score persistence reference; not confirmatory",sourceResultRef:"8578eb9e1b5bb69ee9831e070bba67977aa1a178",checks,maxError,rows:out};
}
if(require.main===module){let a=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,"utf8")));console.log(JSON.stringify(persistence(a[0],a.slice(1).flat()),null,2))}
module.exports=persistence;
