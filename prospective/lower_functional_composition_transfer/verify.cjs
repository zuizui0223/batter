function verify(arms,targets,pairs,fits){
 const sum=a=>a.reduce((s,v)=>s+v,0),avg=a=>a.length?sum(a)/a.length:null,uniq=a=>[...new Set(a)];let checks=0,maxError=0;
 function ck(x,y,tol=1e-8){if(x===null&&y===null)return;if(x===null||y===null||!Number.isFinite(x)||!Number.isFinite(y)||Math.abs(x-y)>tol)throw Error("mismatch "+x+" "+y);checks++;maxError=Math.max(maxError,Math.abs(x-y))}
 function softmax(z){let mx=Math.max(...z),a=z.map(x=>Math.exp(x-mx)),s=sum(a);return a.map(x=>x/s)}
 function ce(y,p){return -sum(y.map((v,i)=>v*Math.log(p[i])))}
 function tv(a,b){return sum(a.map((v,i)=>Math.abs(v-b[i])))/2}
 const tmap=new Map(fits.map(f=>[[f.arm,f.layer,f.held,f.model].join("|"),f]));if(tmap.size!==fits.length)throw Error("duplicate fits");
 const dietMap={}; // use exact static labels in stored feature names, filled from frozen diet roster by caller if needed.
 for(const f of fits){if(f.trainForests.includes(f.held))throw Error("forest leakage");ck(f.b.length,f.terms.length);if(f.maxGradient>1e-7)throw Error("gradient")}
 for(const r of targets){ck(sum(r.y),1);for(const [m,v] of Object.entries(r.pred)){ck(sum(v.p),1);ck(r.loss[m].ce,ce(r.y,v.p));ck(r.loss[m].tv,tv(r.y,v.p));if(m==="N")for(const p of v.p)ck(p,1/r.sp.length)}}
 for(const r of pairs){ck(sum(r.pa),1);ck(sum(r.pb),1);ck(r.actual.tv,tv(r.pa,r.pb));ck(r.actual.b,1-r.actual.w/r.actual.mean);for(const [m,v] of Object.entries(r.predictions)){ck(sum(v.p),1);ck(v.tv,tv(r.pa,v.p));if(v.b!==null)ck(v.b,1-v.w/v.mean);ck(r.loss[m].buffer,v.b===null?null:Math.abs(v.b-r.actual.b));ck(r.loss[m].diagTV,Math.abs(v.tv-r.actual.tv));ck(r.loss[m].diagW,Math.abs(v.w-r.actual.w));ck(r.loss[m].ce,ce(r.pb,v.p));ck(r.loss[m].tv,tv(r.pb,v.p))}ck(r.loss.B0.buffer,r.donor.b===null?null:Math.abs(r.donor.b-r.actual.b));ck(r.loss.B1.buffer,Math.abs(r.actual.b))}
 function aggregate(rr,models,metrics,paired){
  const fields=models.flatMap(m=>metrics.map(k=>[m,k])),rows=rr.map(r=>({t:r.targetForest,ref:r.referenceForest,...Object.fromEntries(fields.map(([m,k])=>[m+"_"+k,r.loss[m][k]]))}));
  const get=(rs,f)=>uniq(rs.map(r=>r.t)).map(t=>{let q=rs.filter(r=>r.t===t),refs=paired?uniq(q.map(r=>r.ref)):["all"];return avg(refs.map(s=>avg(q.filter(r=>!paired||r.ref===s).map(f))))});
  let scores=Object.fromEntries(fields.map(([m,k])=>{let x=m+"_"+k;return [x,avg(get(rows,r=>r[x]))]})),contrasts=[];
  for(const m of models)for(const base of models)if(m!==base)for(const metric of metrics){let f=r=>r[base+"_"+metric]-r[m+"_"+metric],by=get(rows,f),deletions=uniq(rows.map(r=>r.t)).map(t=>get(rows.filter(r=>r.t!==t&&(!paired||r.ref!==t)),f)).filter(a=>a.length).map(avg);
  contrasts.push({m,base,metric,meanGain:avg(by),wins:by.filter(v=>v>1e-12).length,deleteRange:deletions.length?[Math.min(...deletions),Math.max(...deletions)]:null})}
  return {scores,contrasts,rows:rows.length,forests:uniq(rows.map(r=>r.t)).length};
 }
 for(const a of arms.filter(a=>["primary","full36"].includes(a.name)))for(const h of ["U","L"]){
  let T=targets.filter(r=>r.arm===a.name&&r.layer===h),P=pairs.filter(r=>r.arm===a.name&&r.layer===h),B=P.filter(r=>[...a.models,"B0","B1"].every(m=>r.loss[m].buffer!==null));
  for(const [key,rows,models,metrics,paired] of [["composition",T,a.models,["ce","tv","WJ","WD","WA"],false],["pairComposition",P,a.models,["ce","tv","WJ","diagTV","diagW"],true],["buffer",B,[...a.models,"B0","B1"],["buffer"],true]]){
   let z=aggregate(rows,models,metrics,paired),s=a.stats[h][key];ck(z.rows,s.rows);ck(z.forests,s.forests);for(const k of Object.keys(z.scores))ck(z.scores[k],s.means[k]);
   for(const c of z.contrasts){let o=s.contrasts.find(x=>x.model===c.m&&x.base===c.base).metrics.find(x=>x.metric===c.metric);ck(c.meanGain,o.meanGain);ck(c.wins,o.wins);if(c.deleteRange===null){if(o.deleteRange!==null)throw Error("delete")}else{ck(c.deleteRange[0],o.deleteRange[0]);ck(c.deleteRange[1],o.deleteRange[1]);}}
  }
 }
 return {checks,maxError,targets:targets.length,pairs:pairs.length,fits:fits.length,scope:"Primary and full36 saved probabilities, losses, buffer identities and forest-weighted/deletion summaries; not independent transport solver rerun."};
}
if(require.main===module){const fs=require('fs');const a=process.argv.slice(2).map(x=>JSON.parse(fs.readFileSync(x,'utf8')));console.log(JSON.stringify(verify(a[0].arms,a[1],a[2],a[3])));}
module.exports=verify;
