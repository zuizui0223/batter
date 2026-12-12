function verify(r){
 const sum=a=>a.reduce((s,x)=>s+x,0),avg=a=>a.length?sum(a)/a.length:null,uniq=a=>[...new Set(a)];let checks=0,maxError=0;
 function ck(a,b,tol=1e-9){if(a===null&&b===null)return;let e=Math.abs(a-b);if(a===null||b===null||!Number.isFinite(e)||e>tol)throw Error("mismatch "+a+" "+b);checks++;maxError=Math.max(e,maxError);}
 function agg(rows,fn){return avg(uniq(rows.map(x=>x.forest)).map(f=>avg(rows.filter(x=>x.forest===f).map(fn))))}
 for(const p of r.panels){for(const c of Object.values(p.contrasts)){ck(sum(c.groups.map(g=>g.between)),c.between);ck(sum(c.groups.map(g=>g.within)),c.within);ck(c.between+c.within,c.total);ck(sum(c.groups.map(g=>g.Y)),1);for(const g of c.groups)if(g.Y>0)ck(g.conditional*g.Y,g.within);}}
 const outputs=[];
 for(const a of r.arms){
   let p=r.panels.filter(x=>x.arm===a.arm),u=p.filter(x=>x.layer==="U"),l=p.filter(x=>x.layer==="L");
   for(const [h,z] of [["U",u],["L",l]])for(const k of Object.keys(a.byLayer[h].comparisons))for(const m of ["between","within","total"])ck(agg(z,x=>x.contrasts[k][m]),a.byLayer[h].comparisons[k].means[m]);
   for(const m of ["between","within","total"])ck(a.byLayer.L.comparisons.G_S.means[m]-a.byLayer.U.comparisons.G_S.means[m],a.pair.means[m]);
   ck(a.pair.means.mass+a.pair.means.skill+a.pair.means.unmatched,a.pair.means.within);
   for(const x of a.matched){ck(x.mass+x.skill,x.Y_L*x.L-x.Y_U*x.U);}
   let genera=uniq(p.flatMap(x=>x.contrasts.G_S.groups.map(g=>g.g)));
   let byGenus=genera.map(g=>{let U=agg(u,x=>x.contrasts.G_S.groups.find(z=>z.g===g)?.within??0),L=agg(l,x=>x.contrasts.G_S.groups.find(z=>z.g===g)?.within??0);return {g,U,L,diff:L-U};});
   ck(sum(byGenus.map(x=>x.U)),a.byLayer.U.comparisons.G_S.means.within);ck(sum(byGenus.map(x=>x.L)),a.byLayer.L.comparisons.G_S.means.within);ck(sum(byGenus.map(x=>x.diff)),a.pair.means.within);
   let equalCond=z=>{let q=uniq(z.map(x=>x.panel)).map(k=>{let v=z.filter(x=>x.panel===k);return {forest:v[0].forest,diff:avg(v.map(x=>x.diff)),U:avg(v.map(x=>x.U)),L:avg(v.map(x=>x.L))}});return {forests:uniq(q.map(x=>x.forest)).length,means:Object.fromEntries(["U","L","diff"].map(k=>[k,agg(q,x=>x[k])]))}};
   let all=equalCond(a.matched);for(const k of ["U","L","diff"])ck(all.means[k],a.equalGroups.means[k]);
   let deleteGenus=uniq(a.matched.map(x=>x.g)).map(g=>({g,...equalCond(a.matched.filter(x=>x.g!==g))}));
   outputs.push({arm:a.arm,byGenus:byGenus.filter(g=>Math.abs(g.diff)>1e-12||Math.abs(g.U)+Math.abs(g.L)>1e-12).sort((x,y)=>Math.abs(y.diff)-Math.abs(x.diff)),deleteGenus,carollia:a.matched.filter(x=>x.g==="carollia").map(x=>({forest:x.forest,sp:x.sp,U:x.U,L:x.L,diff:x.diff,Y_U:x.Y_U,Y_L:x.Y_L}))});
 }
 for(const a of r.foodAudit){let z=a.rows.filter(x=>x.eligible&&x.positive);ck(a.admittedRows,z.length);ck(a.eligibleRows,a.rows.length);ck(a.coverage,z.length/a.rows.length);ck(a.nForests,uniq(z.map(x=>x.forest)).length);ck(a.nPairs,uniq(z.map(x=>x.pair)).length);for(const v of z){let f=v.food;ck(f.jaccard,1-f.shared.length/(f.shared.length+f.onlyA.length+f.onlyB.length));}}
 return {checks,maxError,outputs,resourceExamples:r.foodAudit.find(a=>a.arm==="primary"&&a.settings.source==="combined_clean"&&a.settings.geo==="outside"&&a.cutoff===5).rows.filter(x=>x.eligible&&x.positive),note:"Post-result genus accounting, no new fit or causal attribution. Deleting a genus in the matched equal-group summary changes its roster and forest support; no confirmatory inference."};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(verify(JSON.parse(fs.readFileSync(process.argv[2],'utf8')))));}
module.exports=verify;
