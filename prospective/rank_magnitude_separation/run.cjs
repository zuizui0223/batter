function run(raw,union){
 const ledger=JSON.parse(raw),rubio=new Set(JSON.parse(union).traits.filter(x=>x.source==="Rubio").map(x=>x.species));
 const avg=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null,uniq=a=>[...new Set(a)],gen=s=>s.split("_")[0],sgn=x=>Math.abs(x)<1e-12?0:Math.sign(x),acc=(x,y)=>(1+sgn(x)*sgn(y))/2,clamp=x=>Math.max(1e-15,Math.min(1-1e-15,x)),sig=x=>x>=0?1/(1+Math.exp(-x)):Math.exp(x)/(1+Math.exp(x)),soft=x=>Math.max(0,x)+Math.log1p(Math.exp(-Math.abs(x)));
 const count=z=>({rows:z.length,forests:uniq(z.map(x=>x.forest)).length,taxa:uniq(z.flatMap(x=>[x.a,x.b])).length,pairs:uniq(z.map(x=>x.id)).length});
 const group=z=>uniq(z.map(x=>x.forest)).map(f=>{let p=z.filter(x=>x.forest===f);return {f,p,ids:uniq(p.map(x=>x.id))}});
 function weights(z){let w=new Map,g=group(z);for(let q of g)for(let id of q.ids){let r=q.p.filter(x=>x.id===id);for(let x of r)w.set(x,1/g.length/q.ids.length/r.length)}return w}
 let audit={ridgeFits:0,logisticFits:0,magFits:0,normalResidual:0,logisticGradient:0,maxIterations:0,replayChecks:0,replayError:0,supportChecks:0};
 function solve(A,b){let n=b.length,a=A.map((x,i)=>[...x,b[i]]);for(let i=0;i<n;i++){let j=i;for(let k=i+1;k<n;k++)if(Math.abs(a[k][i])>Math.abs(a[j][i]))j=k;[a[i],a[j]]=[a[j],a[i]];let p=a[i][i];if(Math.abs(p)<1e-14)throw Error("singular");for(let k=i;k<=n;k++)a[i][k]/=p;for(let j=0;j<n;j++)if(j!==i){let v=a[j][i];for(let k=i;k<=n;k++)a[j][k]-=v*a[i][k]}}return a.map(x=>x[n]);}
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 function train(tr,cols,kind){
  let w=weights(tr),m=kind==="mag",log=kind==="logistic",feat=r=>cols.map(j=>m?Math.abs(r.x[j]):r.x[j]),sc=cols.map((j,k)=>Math.sqrt(tr.reduce((s,r)=>s+w.get(r)*feat(r)[k]**2,0))||1),x=r=>[...(m?[1]:[]),...feat(r).map((v,k)=>v/sc[k])],y=r=>m?Math.abs(r.y):log?(1+sgn(r.y))/2:r.y,rows=tr.map(r=>({x:x(r),y:y(r),w:w.get(r)})),p=cols.length+(m?1:0),pen=Array.from({length:p},(_,i)=>m&&i===0?0:.1);
  let b=Array(p).fill(0);
  if(!log){let A=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>i===j?pen[i]:0)),u=Array(p).fill(0);for(let r of rows)for(let i=0;i<p;i++){u[i]+=r.w*r.x[i]*r.y;for(let j=0;j<p;j++)A[i][j]+=r.w*r.x[i]*r.x[j]}b=solve(A,u);audit.normalResidual=Math.max(audit.normalResidual,...A.map((v,i)=>Math.abs(dot(v,b)-u[i])));audit[m?"magFits":"ridgeFits"]++;
  }else{
   function calc(b){let loss=b.reduce((s,v,i)=>s+.5*pen[i]*v*v,0),g=b.map((v,i)=>v*pen[i]),H=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>i===j?pen[i]:0));for(let r of rows){let z=dot(b,r.x),q=sig(z);loss+=r.w*(soft(z)-r.y*z);for(let i=0;i<p;i++){g[i]+=r.w*r.x[i]*(q-r.y);for(let j=0;j<p;j++)H[i][j]+=r.w*q*(1-q)*r.x[i]*r.x[j]}}return {loss,g,H};}
   let it=0,done=false;for(;it<100;it++){let o=calc(b),norm=Math.max(...o.g.map(Math.abs));if(norm<1e-10){done=true;break;}let step=solve(o.H,o.g),alpha=1,ok=false;for(let j=0;j<40;j++){let t=b.map((v,i)=>v-alpha*step[i]);if(calc(t).loss<=o.loss+1e-15){b=t;ok=true;break}alpha/=2;}if(!ok)break;}
   let o=calc(b),grad=Math.max(...o.g.map(Math.abs));audit.logisticGradient=Math.max(audit.logisticGradient,grad);audit.maxIterations=Math.max(audit.maxIterations,it);if(!done&&grad>=1e-9)throw Error("logistic nonconvergence "+grad);audit.logisticFits++;
  }
  return {coef:b,scale:sc,predict:r=>{let v=dot(b,x(r));return log?sig(v):m?Math.max(0,v):v;}};
 }
 const cols={W:[0],D:[0,1],F:[0,2],B:[0,1,2]},models=Object.keys(cols);
 function score(z){
  let by=group(z).map(q=>{let A=fn=>avg(q.ids.map(id=>avg(q.p.filter(x=>x.id===id).map(fn))));let o={forest:q.f,rows:q.p.length,pairs:q.ids.length};
   o.zero={signedMSE:A(x=>x.y*x.y),rank:.5,ce:Math.log(2),brier:.25};o.M0={gapMSE:A(x=>(x.mag0-Math.abs(x.y))**2),gapMAE:A(x=>Math.abs(x.mag0-Math.abs(x.y)))};
   for(let k of models){o[k]={ridgeMSE:A(x=>(x.pred[k].ridge-x.y)**2),ridgeRank:A(x=>acc(x.pred[k].ridge,x.y)),logRank:A(x=>acc(x.pred[k].p-.5,x.y)),ce:A(x=>{let p=clamp(x.pred[k].p),y=(1+sgn(x.y))/2;return -y*Math.log(p)-(1-y)*Math.log(1-p)}),brier:A(x=>(x.pred[k].p-(1+sgn(x.y))/2)**2),ridgeGapMSE:A(x=>(Math.abs(x.pred[k].ridge)-Math.abs(x.y))**2),ridgeGapMAE:A(x=>Math.abs(Math.abs(x.pred[k].ridge)-Math.abs(x.y))),gapMSE:A(x=>(x.pred[k].mag-Math.abs(x.y))**2),gapMAE:A(x=>Math.abs(x.pred[k].mag-Math.abs(x.y))),twoMSE:A(x=>(x.pred[k].two-x.y)**2),rankScaleMSE:A(x=>(x.pred[k].rankScale-x.y)**2)};}
   return o;});
  let means={};for(let k of ["zero","M0",...models])means[k]=Object.fromEntries(Object.keys(by[0]?.[k]??{}).map(m=>[m,avg(by.map(x=>x[k][m]))]));
  function contrast(name,fn){let g=by.map(x=>({forest:x.forest,gain:fn(x)}));return {name,gain:avg(g.map(x=>x.gain)),wins:g.filter(x=>x.gain>1e-12).length,losses:g.filter(x=>x.gain< -1e-12).length,by:g,leave:g.map(x=>({omit:x.forest,gain:avg(g.filter(y=>y.forest!==x.forest).map(y=>y.gain))}))}}
  let contrasts=[];for(let k of models){for(let [n,fn] of [["rankLogVsRidge",x=>x[k].logRank-x[k].ridgeRank],["ceVsChance",x=>x.zero.ce-x[k].ce],["rankVsChance",x=>x[k].logRank-.5],["gapVsM0",x=>x.M0.gapMSE-x[k].gapMSE],["gapVsRidgeAbs",x=>x[k].ridgeGapMSE-x[k].gapMSE],["twoVsRidge",x=>x[k].ridgeMSE-x[k].twoMSE],["twoVsZero",x=>x.zero.signedMSE-x[k].twoMSE],["twoVsRankScale",x=>x[k].rankScaleMSE-x[k].twoMSE]])contrasts.push(contrast(k+"_"+n,fn));}
  for(let [a,b] of [["W","D"],["W","F"],["W","B"],["F","B"],["D","B"]]){contrasts.push(contrast(a+"_"+b+"_CE",x=>x[a].ce-x[b].ce));contrasts.push(contrast(a+"_"+b+"_rank",x=>x[b].logRank-x[a].logRank));contrasts.push(contrast(a+"_"+b+"_gap",x=>x[a].gapMSE-x[b].gapMSE));}
  return {means,by,contrasts};
 }
 let arms=[];
 for(let q of ledger.filter(x=>x.settings.roster==="fruit"&&x.settings.mode==="D5"&&["combined_clean","combined_expanded"].includes(x.settings.source))){
  let sensitivities=q.settings.source==="combined_expanded"?["fixed","omitSalto","omitRubio"]:["fixed"];
  for(let mode of sensitivities){
   let pairs=q.pairs.filter(x=>mode==="fixed"||mode==="omitSalto"&&x.forest!=="SaltoMorato"||mode==="omitRubio"&&!rubio.has(x.a)&&!rubio.has(x.b));
   let cache=new Map,eligible=[],stops=[];for(let x of pairs){let gs=uniq([gen(x.a),gen(x.b)]).sort(),k=x.forest+"|"+gs.join("|");if(!cache.has(k)){let tr=pairs.filter(y=>y.forest!==x.forest&&!gs.includes(gen(y.a))&&!gs.includes(gen(y.b))),c=count(tr);cache.set(k,{tr,c,ok:c.forests>=3&&c.taxa>=5&&c.pairs>=15});}let o=cache.get(k);(o.ok?eligible:stops).push({...x,k,support:o.c});}
   let c=count(eligible),coverage=pairs.length?eligible.length/pairs.length:null,pass=c.forests>=5&&c.taxa>=10&&c.pairs>=20&&coverage>=.7;
   if(mode==="fixed"){if(eligible.length!==q.eligibleRows.length)throw Error("support count");for(let x of eligible){let o=q.eligibleRows.find(y=>y.forest===x.forest&&y.condition===x.condition&&y.id===x.id);if(!o||JSON.stringify(o.support)!==JSON.stringify(x.support))throw Error("support replay");audit.supportChecks++;}}
   let predictions=[],coeff=[],summary=null;if(pass){let fitted=new Map;for(let x of eligible){if(!fitted.has(x.k)){let tr=cache.get(x.k).tr,w=weights(tr),mag0=tr.reduce((s,r)=>s+w.get(r)*Math.abs(r.y),0);let fm=Object.fromEntries(models.map(k=>[k,Object.fromEntries(["ridge","logistic","mag"].map(t=>[t,train(tr,cols[k],t)]))]));fitted.set(x.k,{fm,mag0});coeff.push({k:x.k,mag0,models:Object.fromEntries(models.map(k=>[k,Object.fromEntries(["ridge","logistic","mag"].map(t=>[t,{coef:fm[k][t].coef,scale:fm[k][t].scale}]))]))});}
     let {fm,mag0}=fitted.get(x.k),pred={};for(let k of models){let ridge=fm[k].ridge.predict(x),p=fm[k].logistic.predict(x),mag=fm[k].mag.predict(x);pred[k]={ridge,p,mag,two:(2*p-1)*mag,rankScale:(2*p-1)*mag0};if(mode==="fixed"){let old=q.pred.find(y=>y.forest===x.forest&&y.condition===x.condition&&y.id===x.id);if(!old)throw Error("missing old pred");let err=Math.abs(ridge-old.pred[k]);audit.replayError=Math.max(audit.replayError,err);audit.replayChecks++;if(err>1e-9)throw Error("ridge replay "+err);}}
     predictions.push({...x,mag0,pred});}summary=score(predictions);}
   arms.push({settings:{...q.settings,sensitivity:mode},eligible:count(pairs),strict:{...c,coverage,pass},summary,predictions,coeff,stops});
  }
 }
 return {audit,rubio:[...rubio],arms};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(run(...process.argv.slice(2).map(p=>fs.readFileSync(p,'utf8')))));}
module.exports=run;
