function verify(arms,pairs){
  const avg=a=>a.length?a.reduce((s,v)=>s+v,0)/a.length:null,uniq=a=>[...new Set(a)];let checks=0,maxError=0;
  function ck(a,b){if(a===null&&b===null)return;if(a===null||b===null||!Number.isFinite(a)||!Number.isFinite(b)||Math.abs(a-b)>1e-8)throw Error("mismatch "+a+" "+b);checks++;maxError=Math.max(maxError,Math.abs(a-b))}
  const lookup=new Map(pairs.map(x=>[x.id+"::"+x.h,x]));if(lookup.size!==pairs.length)throw Error("duplicate pair layer");
  function identities(z){const W=(z.w0+z.w1)/2,Q=(z.q0+z.q1)/2;ck(z.W,W);ck(z.Q,Q);ck(z.S,W+Q-z.d);ck(z.phiW,(z.d+W-Q)/2);ck(z.phiQ,(z.d+Q-W)/2);ck(z.orderW,z.w1-z.w0);ck(z.orderQ,z.q1-z.q0);if(z.w0+z.q1<z.d-1e-8||z.q0+z.w1<z.d-1e-8)throw Error("triangle")}
  for(const r of pairs){identities(r.TV);for(const t of ["all","genus"])for(const m of ["D","A","J"]){let v=r.metrics[t][m];identities(v.observed);identities(v.mean);if(!v.attribution)continue;let a=v.attribution,n=v.mean,o=v.observed;ck(a.total,1-o.d/n.d);ck(a.w,(n.phiW-o.phiW)/n.d);ck(a.q,(n.phiQ-o.phiQ)/n.d);ck(a.diff,a.w-a.q);ck(a.w+a.q,a.total);ck(v.path.w,(n.W-o.W)/n.d);ck(v.path.q,(n.Q-o.Q)/n.d);ck(v.path.slack,(o.S-n.S)/n.d);ck(v.path.w+v.path.q+v.path.slack,a.total)}}
  function aggregate(rows,fields){
    const fp=uniq(rows.map(r=>[r.a,r.b].sort().join("|"))).map(k=>{let a=rows.filter(r=>[r.a,r.b].sort().join("|")===k);return {a:a[0].a,b:a[0].b,...Object.fromEntries(fields.map(k=>[k,avg(a.map(r=>r[k]))]))}});
    function reduce(fp){let forests=uniq(fp.flatMap(x=>[x.a,x.b]));let by=forests.map(f=>{let z=fp.filter(x=>x.a===f||x.b===f);return {forest:f,...Object.fromEntries(fields.map(k=>[k,avg(z.map(x=>x[k]))]))}});return {by,mean:Object.fromEntries(fields.map(k=>[k,avg(by.map(x=>x[k]))])),wins:Object.fromEntries(fields.map(k=>[k,by.filter(x=>x[k]>1e-12).length]))}}
    let z=reduce(fp),del=z.by.map(x=>reduce(fp.filter(p=>p.a!==x.forest&&p.b!==x.forest)).mean);return {...z,rows:rows.length,forestPairs:fp.length,forests:z.by.length,deleteRanges:Object.fromEntries(fields.map(k=>{let v=del.map(x=>x[k]).filter(x=>x!==null);return [k,v.length?[Math.min(...v),Math.max(...v)]:null]}))};
  }
  const edges=[];
  for(const a of arms)for(const t of ["all","genus"])for(const m of ["D","A","J"])for(const h of ["U","L","both"]){
    let hs=h==="both"?["U","L"]:[h],s=a.stats[t][m][h],fields=Object.keys(s.means),rows=[],er=[];
    for(const id of a.ids){
      let rs=hs.map(h=>lookup.get(id+"::"+h));if(rs.some(x=>!x))throw Error("missing pair");
      if(rs.some(r=>!r.metrics[t][m].attribution||(t==="genus"&&!r.metrics[t][m].informative)))continue;
      let vals=rs.map(r=>{let v=r.metrics[t][m],o=v.observed,n=v.mean,T=r.TV;return {...v.attribution,pathW:v.path.w,pathQ:v.path.q,pathSlack:v.path.slack,obs:o.d/T.d,ref:n.d/T.d,tv:T.d,tvW:T.W,tvQ:T.Q,tvSlack:T.S,tvPhiW:T.phiW,tvPhiQ:T.phiQ,obsW:o.W,obsQ:o.Q,obsSlack:o.S,refW:n.W,refQ:n.Q,refSlack:n.S,obsOrderW:o.orderW,obsOrderQ:o.orderQ}});
      rows.push({a:rs[0].a,b:rs[0].b,...Object.fromEntries(fields.map(k=>[k,avg(vals.map(x=>x[k]))]))});
      // Pre-specified edge-level per-unit diagnostics, separate normalization; do not add to endpoint ratio.
      let ee=rs.map(r=>{let v=r.metrics[t][m],o=v.observed,n=v.mean,T=r.TV,ans={};for(const g of ["w","q"]){let ks=[g+"0",g+"1"].filter(k=>T[k]>1e-12&&n[k]>1e-12*T[k]);if(ks.length!==2)return null;ans[g+"Obs"]=avg(ks.map(k=>o[k]/T[k]));ans[g+"Ref"]=avg(ks.map(k=>n[k]/T[k]));ans[g+"Reduction"]=avg(ks.map(k=>1-o[k]/n[k]));ans[g+"TV"]=avg(ks.map(k=>T[k]))}ans.diff=ans.wReduction-ans.qReduction;return ans});
      if(ee.every(Boolean)){let ef=Object.keys(ee[0]);er.push({a:rs[0].a,b:rs[0].b,...Object.fromEntries(ef.map(k=>[k,avg(ee.map(x=>x[k]))]))})}
    }
    let z=aggregate(rows,fields);for(const k of ["rows","forestPairs","forests"])ck(z[k],s[k]);for(const k of fields){ck(z.mean[k],s.means[k]);ck(z.wins[k],s.wins[k]);if(z.deleteRanges[k]===null||s.deleteRanges[k]===null){if(z.deleteRanges[k]!==s.deleteRanges[k])throw Error("delete mismatch")}else {ck(z.deleteRanges[k][0],s.deleteRanges[k][0]);ck(z.deleteRanges[k][1],s.deleteRanges[k][1])}}
    if(er.length){let e=aggregate(er,Object.keys(er[0]).filter(k=>k!=="a"&&k!=="b"));edges.push({arm:a.name,scope:a.scope,type:t,domain:m,layer:h,...e})}
  }
  return {checks,maxError,pairLayerRows:pairs.length,arms:arms.length,edgeSummaries:edges,limit:"Algebra and forest aggregation replay from saved pair costs; not independent refitting of all permutations or source-independent validation."};
}
if(require.main===module){const fs=require('fs'),r=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),p=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));console.log(JSON.stringify(verify(r.arms,p)));}
module.exports=verify;
