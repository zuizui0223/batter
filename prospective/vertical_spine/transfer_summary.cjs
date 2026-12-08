function summarizeTransfer(j,parts,forest,source) {
 const mean=a=>a.reduce((s,x)=>s+x,0)/a.length,gen=s=>s.split("_")[0],uniq=a=>[...new Set(a)],models=["C","P","T","E"];
 const strict={split:"strict",keys:parts[0].keys,out:parts.flatMap(x=>x.out)};
 const key=(split,r)=>split==="strict"?r.forest+"|"+gen(r.species):split==="source"?r.source:r.forest;
 let checks=0;const assert=(b,msg)=>{checks++;if(!b)throw Error(msg)};
 const diagnostics=[];
 function audit(z){
  const expected=uniq(j.rows.map(r=>key(z.split,r)));assert(JSON.stringify(expected)===JSON.stringify(z.keys),"key list");assert(z.out.length===expected.length,"fold count");
  let ids=[];
  for(let x of z.out){assert(expected.includes(x.key),"key exists");let te=j.rows.map((r,i)=>[r,i]).filter(([r])=>key(z.split,r)===x.key).map(x=>x[1]);let tr=j.rows.filter(r=>z.split==="strict"?r.forest!==j.rows[te[0]].forest&&gen(r.species)!==gen(j.rows[te[0]].species):key(z.split,r)!==x.key);
   assert(JSON.stringify(te)===JSON.stringify(x.stop?x.test:x.pred.map(r=>r.id)),"test IDs "+x.key);
   if(x.n!==undefined)assert(x.n===tr.length,"training count "+x.key);
   ids.push(...te);
   if(x.stop){diagnostics.push({split:z.split,key:x.key,rows:te.length,reason:x.stop,diagnostics:x.diagnostics??null});continue}
   assert(x.diagnostics.length===4&&x.diagnostics.every(d=>d[0]<=1e-4&&d[1]<=1e-5),"convergence");
   for(let p of x.pred){let r=j.rows[p.id];assert(p.forest===r.forest&&p.species===r.species&&p.source===r.source&&p.high===r.high&&p.low===r.low,"identity "+p.id);assert(p.probs.length===4&&p.probs.every(v=>Number.isFinite(v)&&v>0&&v<1),"probability")}
  }
  assert(ids.length===j.rows.length&&uniq(ids).length===j.rows.length,"row coverage");
  return z.out.flatMap(x=>x.pred??[]);
 }
 let F=audit(forest),S=audit(strict),R=audit(source);
 function scores(rows){
  let byForest=Object.entries(Object.groupBy(rows,x=>x.forest)).map(([f,v])=>({forest:f,n:v.length,taxa:uniq(v.map(x=>x.species)).length,ce:models.map((_,k)=>mean(Object.values(Object.groupBy(v,x=>x.species)).map(a=>mean(a.map(x=>-(x.high*Math.log(x.probs[k])+x.low*Math.log(1-x.probs[k]))/(x.high+x.low)))))),mae:models.map((_,k)=>mean(Object.values(Object.groupBy(v,x=>x.species)).map(a=>mean(a.map(x=>Math.abs(x.high/(x.high+x.low)-x.probs[k]))))))}));
  let ce=models.map((_,k)=>mean(byForest.map(x=>x.ce[k]))),mae=models.map((_,k)=>mean(byForest.map(x=>x.mae[k])));
  let contrasts={};for(let [a,b] of [[0,1],[1,2],[2,3],[1,3]]){let k=models[b]+"-"+models[a],d=byForest.map(x=>x.ce[a]-x.ce[b]),dm=byForest.map(x=>x.mae[a]-x.mae[b]),del=d.map((_,i)=>mean(d.filter((_,k)=>k!==i)));contrasts[k]={gain:mean(d),relative_pct:100*mean(d)/ce[a],wins:d.filter(v=>v>0).length,deletion:[Math.min(...del),Math.max(...del)],mae_gain:mean(dm),mae_wins:dm.filter(v=>v>0).length}}
  return {n:rows.length,forests:byForest.length,taxa:uniq(rows.map(x=>x.species)).length,coverage:rows.length/j.rows.length,ce,mae,contrasts,byForest};
 }
 const matched=new Set(S.map(r=>r.id)),rs=new Set(R.map(r=>r.id)),fm=F.filter(r=>matched.has(r.id)),fr=F.filter(r=>rs.has(r.id));
 const sourceMatch=Math.max(...R.flatMap(r=>r.probs.map((v,k)=>Math.abs(v-F.find(x=>x.id===r.id).probs[k]))));assert(sourceMatch<1e-12,"source differs from forest");
 let out={models,forest:scores(F),strict:scores(S),source:scores(R),forest_matched_strict:scores(fm),forest_matched_source:scores(fr),stops:diagnostics,source_match_max:sourceMatch,checks};
 out.gate=["forest","strict"].every(s=>{let z=out[s];return z.forests>=6&&z.coverage>=.8&&["E-T","E-P"].every(k=>z.contrasts[k].gain>0&&z.contrasts[k].wins>z.forests/2)});
 return out;
}
module.exports=summarizeTransfer;
