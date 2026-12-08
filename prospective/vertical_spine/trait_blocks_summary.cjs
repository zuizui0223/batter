function summarize(a,b){
 const mean=a=>a.reduce((s,x)=>s+x,0)/a.length,uniq=a=>[...new Set(a)],models=["P","W","D","A","T"];let checks=a.checks+b.checks,stops=[...a.stops,...b.stops],rows=[...a.rows,...b.rows],oldN=a.oldN+b.oldN,oldFolds=a.oldFolds+b.oldFolds,scoredFolds=a.scoredFolds+b.scoredFolds;
 function assert(x,m){checks++;if(!x)throw Error(m)}
 assert(oldN===88&&oldFolds===69,"eligible support");assert(rows.length===uniq(rows.map(x=>x.id)).length,"unique rows");assert(rows.length+stops.reduce((s,x)=>s+x.rows,0)===oldN,"coverage");
 const byForest=Object.entries(Object.groupBy(rows,x=>x.forest)).map(([forest,v])=>({forest,n:v.length,taxa:uniq(v.map(x=>x.species)).length,ce:models.map((_,k)=>mean(Object.values(Object.groupBy(v,x=>x.species)).map(a=>mean(a.map(x=>-(x.high*Math.log(x.probs[k])+x.low*Math.log(1-x.probs[k]))/(x.high+x.low)))))),mae:models.map((_,k)=>mean(Object.values(Object.groupBy(v,x=>x.species)).map(a=>mean(a.map(x=>Math.abs(x.high/(x.high+x.low)-x.probs[k]))))))}));
 const contrasts={};const defs={"W-P":x=>x[0]-x[1],"D-W":x=>x[1]-x[2],"A-W":x=>x[1]-x[3],"T-D":x=>x[2]-x[4],"T-A":x=>x[3]-x[4],"T-W":x=>x[1]-x[4],"T-P":x=>x[0]-x[4],digit:x=>.5*(x[1]-x[2]+x[3]-x[4]),call:x=>.5*(x[1]-x[3]+x[2]-x[4])};
 for(let [name,fn] of Object.entries(defs)){let d=byForest.map(x=>fn(x.ce)),m=byForest.map(x=>fn(x.mae)),del=d.map((_,i)=>mean(d.filter((_,j)=>i!==j)));contrasts[name]={ce_gain:mean(d),wins:d.filter(x=>x>0).length,deletion:[Math.min(...del),Math.max(...del)],mae_gain:mean(m),mae_wins:m.filter(x=>x>0).length,robust:mean(d)>0&&d.filter(x=>x>0).length>d.length/2&&Math.min(...del)>0&&d.length>=6&&rows.length/88>=.8}}
 for(let x of byForest){assert(Math.abs(defs.digit(x.ce)+defs.call(x.ce)-defs["T-W"](x.ce))<1e-12,"CE Shapley");assert(Math.abs(defs.digit(x.mae)+defs.call(x.mae)-defs["T-W"](x.mae))<1e-12,"MAE Shapley")}
 return {models,oldN,oldFolds,scoredFolds,n:rows.length,forests:byForest.length,taxa:uniq(rows.map(x=>x.species)).length,coverage:rows.length/88,ce:models.map((_,i)=>mean(byForest.map(x=>x.ce[i]))),mae:models.map((_,i)=>mean(byForest.map(x=>x.mae[i]))),contrasts,byForest,stops,checks}
}
module.exports=summarize;
