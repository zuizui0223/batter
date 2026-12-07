const fs=require('fs');
function audit(result,ledger){
const avg=x=>x.reduce((s,v)=>s+v,0)/x.length, group=(xs,k)=>{let g=new Map;for(let x of xs){let z=k(x);if(!g.has(z))g.set(z,[]);g.get(z).push(x)}return [...g.values()]}, nested=(rows,fn)=>avg(group(rows,x=>x.f).map(g=>avg(group(g,x=>x.c).map(h=>avg(h.map(fn)))))),acc=(y,p)=>y===0||p===0?.5:Number(Math.sign(y)===Math.sign(p)),models=["P","W","D","A","J","B","C"];
let maxError=0,checks=0;function check(x,y){if(!Number.isFinite(x)||!Number.isFinite(y))throw Error("not finite");maxError=Math.max(maxError,Math.abs(x-y));checks++}
function metrics(rows){let mae={},sign={};for(let m of models){mae[m]=nested(rows,x=>Math.abs(x.y-x.pred[m]));sign[m]=nested(rows,x=>acc(x.y,x.pred[m]))}return{mae,sign,mae_BW:mae.W-mae.B,mae_CA:mae.A-mae.C,sign_BW:sign.B-sign.W,sign_CA:sign.C-sign.A}}
let base=metrics(ledger);for(let m of models){check(base.mae[m],result.roster.forest_equal.mae[m]);check(base.sign[m],result.roster.forest_equal.accuracy[m])}
for(let mode of ["strict","forest"]){let q=metrics(result.result[mode].scored);for(let m of models){check(q.mae[m],result.result[mode].mae[m]);check(q.sign[m],result.result[mode].accuracy[m]);}for(let g of group(result.result[mode].scored,x=>x.f)){let q=metrics(g),s=result.result[mode].by_forest.find(x=>x.forest===g[0].f);for(let m of models){check(q.mae[m],s.mae[m]);check(q.sign[m],s.accuracy[m])}}}
let orient=ledger.flatMap(x=>[x,{...x,a:x.b,b:x.a,y:-x.y,pred:Object.fromEntries(models.map(m=>[m,-x.pred[m]]))}]);
let species=group(orient,x=>x.a).map(g=>({species:g[0].a,genus:g[0].a.split("_")[0],forests:new Set(g.map(x=>x.f)).size,...metrics(g)}));
for(let s of species){let saved=result.roster.bySpecies.find(x=>x.species===s.species);for(let m of models){check(s.mae[m],saved.mae[m]);check(s.sign[m],saved.accuracy[m]);}}
let keys=["mae_BW","mae_CA","sign_BW","sign_CA"];function pool(g){return Object.fromEntries(keys.map(k=>[k,avg(g.map(x=>x[k]))]))}
let genera=group(species,x=>x.genus).map(g=>({genus:g[0].genus,n:g.length,...pool(g)}));
for(let g of genera){let saved=result.roster.byGenus.find(x=>x.genus===g.genus);check(g.mae_BW,saved.BW);check(g.mae_CA,saved.CA)}
let sp=pool(species),ge=pool(genera);check(sp.mae_BW,result.roster.species_equal.BW);check(sp.mae_CA,result.roster.species_equal.CA);check(ge.mae_BW,result.roster.genus_equal.BW);check(ge.mae_CA,result.roster.genus_equal.CA);
let omission=genera.map(g=>({omitted:g.genus,...pool(genera.filter(x=>x.genus!==g.genus))}));
if(maxError>1e-12||ledger.length!==550||species.length!==29||genera.length!==20)throw Error("readback failure");
return{checks,maxError,base,species_equal:sp,genus_equal:ge,species_positive:Object.fromEntries(keys.map(k=>[k,species.filter(x=>x[k]>0).length])),genus_positive:Object.fromEntries(keys.map(k=>[k,genera.filter(x=>x[k]>0).length])),genus_omission_range:Object.fromEntries(keys.map(k=>[k,[Math.min(...omission.map(x=>x[k])),Math.max(...omission.map(x=>x[k]))]])),species,genera,omission}
}
const [a,b,c]=process.argv.slice(2);fs.writeFileSync(c,JSON.stringify(audit(JSON.parse(fs.readFileSync(a)),JSON.parse(fs.readFileSync(b))),null,2)+'\n',{flag:'wx'});
