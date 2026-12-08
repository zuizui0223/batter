function join(newfiles,oldfiles){
 let checks=0,stops=[],rows=[],oldN=0,oldFolds=0,scoredFolds=0;
 function assert(x,m){checks++;if(!x)throw Error(m)}
 for(let i=0;i<newfiles.length;i++){
  let a=JSON.parse(newfiles[i].content),b=JSON.parse(oldfiles[i].content);assert(a.baseline_blob===oldfiles[i].sha,"blob");assert(JSON.stringify(a.models)===JSON.stringify(["W","D","A"]),"model order");
  const eligible=b.out.filter(x=>!x.stop);assert(JSON.stringify(a.out.map(x=>x.key))===JSON.stringify(eligible.map(x=>x.key)),"fold order");
  for(let k=0;k<a.out.length;k++){let x=a.out[k],y=eligible[k];oldN+=y.pred.length;oldFolds++;
   if(x.stop){assert(JSON.stringify(x.test)===JSON.stringify(y.pred.map(p=>p.id)),"stop ids");stops.push({key:x.key,rows:y.pred.length,reason:x.stop,diagnostics:x.diagnostics});continue}
   scoredFolds++;assert(x.n===y.n,"train size");assert(x.diagnostics.length===3&&x.diagnostics.every(v=>v[0]<=1e-4&&v[1]<=1e-5),"convergence");assert(x.pred.length===y.pred.length,"row count");
   for(let h=0;h<x.pred.length;h++){let p=x.pred[h],q=y.pred[h];assert(["id","forest","species","source","high","low"].every(z=>p[z]===q[z]),"same row");assert(p.probs.length===3&&p.probs.every(v=>Number.isFinite(v)&&v>0&&v<1),"valid prediction");rows.push({...p,probs:[q.probs[1],...p.probs,q.probs[2]]})}
  }
 }
 assert(rows.length+stops.reduce((s,x)=>s+x.rows,0)===oldN,"coverage");
 return {oldN,oldFolds,scoredFolds,checks,stops,rows};
}
module.exports=join;
