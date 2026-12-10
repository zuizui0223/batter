function contrastAudit(arms,pairs){
 const avg=x=>x.length?x.reduce((s,v)=>s+v,0)/x.length:null,uniq=x=>[...new Set(x)],map=new Map(pairs.map(r=>[r.id+"::"+r.h,r]));let checks=0,maxError=0;
 function ck(a,b){const d=Math.abs(a-b);if(!Number.isFinite(d)||d>1e-8)throw Error("mismatch");checks++;maxError=Math.max(maxError,d)}
 function summarize(z,fields){
   const g=uniq(z.map(r=>[r.a,r.b].sort().join("|"))).map(key=>{let a=z.filter(r=>[r.a,r.b].sort().join("|")===key);return {a:a[0].a,b:a[0].b,...Object.fromEntries(fields.map(k=>[k,avg(a.map(r=>r[k]))]))}});
   function get(g){let f=uniq(g.flatMap(r=>[r.a,r.b])),by=f.map(s=>{let a=g.filter(r=>r.a===s||r.b===s);return {forest:s,...Object.fromEntries(fields.map(k=>[k,avg(a.map(r=>r[k]))]))}});return {by,means:Object.fromEntries(fields.map(k=>[k,avg(by.map(r=>r[k]))])),wins:Object.fromEntries(fields.map(k=>[k,by.filter(r=>r[k]>1e-12).length]))}}
   let q=get(g),d=q.by.map(r=>get(g.filter(x=>x.a!==r.forest&&x.b!==r.forest)).means);return {rows:z.length,forestPairs:g.length,forests:q.by.length,...q,deleteRanges:Object.fromEntries(fields.map(k=>{let v=d.map(r=>r[k]).filter(x=>x!==null);return [k,v.length?[Math.min(...v),Math.max(...v)]:null]}))};
 }
 function values(r,t){let x=r.metrics[t].J,n=x.mean,o=x.observed,T=r.TV;let z=x.attribution;let ans={...z};for(const g of ["w","q"]){let keys=[g+"0",g+"1"];if(keys.some(k=>T[k]<=1e-12||n[k]<=1e-12*T[k]))throw Error("edge support");ans[g+"Edge"]=avg(keys.map(k=>1-o[k]/n[k]));}ans.edgeDiff=ans.wEdge-ans.qEdge;return ans;}
 let out=[];
 for(const arm of arms.filter(a=>a.scope==="different")){
   let z=arm.ids.map(id=>({U:map.get(id+"::U"),L:map.get(id+"::L")}));if(z.some(v=>!v.U||!v.L))throw Error("missing pair");let fields=["total","w","q","diff","wEdge","qEdge","edgeDiff"];
   let common={};
   for(const h of ["U","L"]){
     let keep=z.filter(v=>v[h].metrics.genus.J.informative&&v[h].metrics.genus.J.attribution&&v[h].metrics.all.J.attribution);
     let rows=keep.map(v=>{let r=v[h],a=values(r,"all"),b=values(r,"genus");return {a:r.a,b:r.b,...Object.fromEntries(fields.flatMap(k=>[["all_"+k,a[k]],["genus_"+k,b[k]],["delta_"+k,a[k]-b[k]]]))}});
     common[h]=summarize(rows,fields.flatMap(k=>["all_"+k,"genus_"+k,"delta_"+k]));
     for(const k of ["total","w","q","diff"]){if(common[h].rows)ck(common[h].means["genus_"+k],arm.stats.genus.J[h].means[k])}
   }
   let layer={};
   for(const t of ["all","genus"]){
     let keep=z.filter(v=>["U","L"].every(h=>v[h].metrics[t].J.attribution&&(t!=="genus"||v[h].metrics[t].J.informative)));
     let rows=keep.map(v=>{let a=values(v.L,t),b=values(v.U,t);return {a:v.L.a,b:v.L.b,...Object.fromEntries(fields.map(k=>[k,a[k]-b[k]]))}});
     layer[t]=summarize(rows,fields);
     for(const k of ["total","w","q","diff"]){if(t==="all"&&layer[t].rows===arm.stats.all.J.U.rows&&layer[t].rows===arm.stats.all.J.L.rows)ck(layer[t].means[k],arm.stats.all.J.L.means[k]-arm.stats.all.J.U.means[k]);}
   }
   out.push({arm:arm.name,common,layer});
 }
 return {checks,maxError,arms:out,interpretation:"Outcome-aware, identical-support diagnostic only; genus permutation does not identify causal taxonomy or phylogeny. Layer contrasts compare paired observational summaries, not population tests."};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(contrastAudit(JSON.parse(fs.readFileSync(process.argv[2],'utf8')).arms,JSON.parse(fs.readFileSync(process.argv[3],'utf8')))));}
module.exports=contrastAudit;
