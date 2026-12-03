// Local support only. Node.js 18+. Run: node local_crowding/support.mjs from functional_layer_manuscript, or any cwd.
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
const files={"pred":"pair_transfer/predictions.csv","context":"pair_transfer/pair_context.csv","strategy":"global_strategy_layers/field_match.csv","forest_pairs":"niche_complementarity/forest_pairs.csv"};
const expected={"pred":"12fe6bd79513ac8618a52e4267a3f41c89c071f2","context":"687610be1c94310dd4b648b5a269451edbd2d6e0","strategy":"1e51992869f51d50fad44c9f3e2b24d0f07f9e27","forest_pairs":"48a6bd750ade86fb06e211c4dca60ba8e8f5c85f"};
function audit(input){
 function ck(x,s){if(!x)throw Error(s)}
 function csv(s){let lines=s.trim().split(/\r?\n/),h=lines.shift().split(",");return lines.map(l=>{ck(!l.includes('"'),"quoted CSV not supported");let a=l.split(",");ck(a.length===h.length,"malformed row");return Object.fromEntries(a.map((v,i)=>[h[i],v]))})}
 const key=(...x)=>x.join("|"),cols=["foraging_stratum","dphy_plant","dphy_vertebrate","dphy_invertebrate"];
 const pred=csv(input.pred).map(({method,forest,a,b})=>({method,forest,a,b})),pc=csv(input.context),fm=csv(input.strategy),fp=csv(input.forest_pairs).map(({method,forest,a,b})=>({method,forest,a,b}));
 ck(pred.length===389&&new Set(pred.map(x=>key(x.method,x.a,x.b))).size===176,"pair roster mismatch");ck(new Set(pred.map(x=>key(x.method,x.forest,x.a,x.b))).size===pred.length,"duplicate prediction");
 const traits=new Map(),pmap=new Map(),roster=new Map(),field=new Map();
 for(let x of fm){ck(Number.isFinite(Number(x.low))&&Number.isFinite(Number(x.high))&&x.low!==""&&x.high!==""&&+x.low>=0&&+x.high>=0,"invalid counts");if(cols.every(c=>x[c]!=="")){const t=key(x.foraging_stratum,...cols.slice(1).map(c=>Number(x[c])));ck(!traits.has(x.species)||traits.get(x.species)===t,"trait conflict "+x.species);traits.set(x.species,t)}const k=key(x.method,x.forest);if(!field.has(k))field.set(k,new Map());let m=field.get(k);m.set(x.species,(m.get(x.species)||0)+Number(x.low)+Number(x.high))}
 for(let x of pc){let k=key(x.method,x.a,x.b);ck(!pmap.has(k),"duplicate pair context");pmap.set(k,x.profile);const a=traits.get(x.a),b=traits.get(x.b);ck(x.profile===(!a||!b?"missing":a===b?"identical":"different"),"strategy disagreement "+k)}
 for(let x of fp){let k=key(x.method,x.forest);if(!roster.has(k))roster.set(k,new Set());roster.get(k).add(x.a);roster.get(k).add(x.b)}
 ck([...roster.values()].reduce((s,x)=>s+x.size,0)===159,"BM roster count mismatch");
 let audits=[];
 function groups(a,prop){let m=new Map();a.forEach((x,i)=>{let k=x[prop];if(!m.has(k))m.set(k,[]);m.get(k).push(i)});return m}
 function sd(a){return Math.sqrt(a.reduce((s,v)=>s+v*v,0)/Math.max(1,a.length))}
 function residual(a,x){let y=x.slice();const g=[groups(a,"pair"),groups(a,"forest")];for(let i=0;i<1000;i++){for(let m of g){for(let idx of m.values()){let avg=idx.reduce((s,j)=>s+y[j],0)/idx.length;for(let j of idx)y[j]-=avg}}}for(let m of g)for(let idx of m.values())ck(Math.abs(idx.reduce((s,j)=>s+y[j],0))<1e-8,"projection not converged");return sd(y)}
 for(let method of ["acoustic","capture"])for(let min of [5,10])for(let mode of ["exact_bm_roster","all_observed"]){
   let a=pred.filter(x=>x.method===method&&pmap.get(key(x.method,x.a,x.b))==="identical").filter(x=>{let m=field.get(key(x.method,x.forest));return m&&m.get(x.a)>=min&&m.get(x.b)>=min}).map(x=>{let panel=key(x.method,x.forest),m=field.get(panel),s=mode==="exact_bm_roster"?[...roster.get(panel)].filter(v=>m.get(v)>=min):[...m].filter(([v,n])=>n>=min).map(([v,n])=>v);ck(s.includes(x.a)&&s.includes(x.b),"focal pair absent");let others=s.filter(v=>v!==x.a&&v!==x.b),t=traits.get(x.a);return {pair:key(x.a,x.b),forest:x.forest,c:others.filter(v=>traits.get(v)===t).length,u:others.filter(v=>!traits.has(v)).length,n:others.length}});
   let g=groups(a,"pair");a=a.filter(x=>g.get(x.pair).length>=2);g=groups(a,"pair");let gs=[...g.values()].map(idx=>idx.map(i=>a[i]));let forest=groups(a,"forest");
   let vary=gs.filter(g=>new Set(g.map(x=>x.c)).size>1),robust=gs.filter(g=>g.some(x=>g.some(y=>x.c>y.c+y.u)));
   let z=a.map(x=>x.c),frac=a.map(x=>x.n-x.u>0?x.c/(x.n-x.u):0);
   audits.push({method,min,mode,rows:a.length,pairs:g.size,forests:forest.size,varyPairs:vary.length,robustVaryPairs:robust.length,missingRows:a.filter(x=>x.u>0).length,completeRows:a.filter(x=>x.u===0).length,sdResidualCount:residual(a,z),sdResidualFraction:residual(a,frac),panels:[...forest].map(([f,idx])=>({f,n:idx.length,cMin:Math.min(...idx.map(i=>a[i].c)),cMax:Math.max(...idx.map(i=>a[i].c))})),supportRows:a});
 }
 return {status:"STOP_NO_INDEPENDENT_LOCAL_CROWDING_SUPPORT",predRows:pred.length,pairCount:new Set(pred.map(x=>key(x.method,x.a,x.b))).size,fieldRows:fm.length,traits:traits.size,forestRoster:[...roster].map(([k,s])=>({panel:k,n:s.size,known:[...s].filter(v=>traits.has(v)).length,types:new Set([...s].filter(v=>traits.has(v)).map(v=>traits.get(v))).size,all5:[...field.get(k)].filter(([v,n])=>n>=5).length})),audits};
}
const input={};
for (const [k,p] of Object.entries(files)) {
  const raw=readFileSync(new URL("../"+p,import.meta.url));
  const sha=createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");
  if(sha!==expected[k]) throw Error("Blob mismatch "+k);
  input[k]=raw.toString("utf8");
}
console.log(JSON.stringify({sourceCommit:"37eec5f9f884733b7e28ae8c354e05f05ed73bd1",sourceBlobs:expected,...audit(input)},null,2));
