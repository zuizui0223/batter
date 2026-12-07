const fs=require('fs');
function audit(j,l){
const ms=["P","W","D","A","J","B","C"],mean=a=>a.length?a.reduce((s,v)=>s+v,0)/a.length:null,group=(a,f)=>{let g=new Map;for(let x of a){let k=f(x);if(!g.has(k))g.set(k,[]);g.get(k).push(x)}return [...g.values()]};let checks=0,error=0,rowN=0;
function eq(x,y){if(x===null&&y===null){checks++;return}if(!Number.isFinite(x)||!Number.isFinite(y))throw Error("nonfinite "+x+" "+y);error=Math.max(error,Math.abs(x-y));checks++}
function metrics(r,m){return {mae:Math.abs(r.y-r.pred[m]),sign:Math.abs(r.y)<1e-12||Math.abs(r.pred[m])<1e-12?.5:+(Math.sign(r.y)===Math.sign(r.pred[m])),stable:+(r.hull[m].stable!==0),stable_correct:+r.hull[m].stable_correct}}
for(let [s,x] of Object.entries(l))for(let [mode,q] of Object.entries(x)){
for(let r of [...q.ledger,...q.sparse_ledger]){rowN++;let y=Math.log((r.a_high+.5)/(r.a_low+.5))-Math.log((r.b_high+.5)/(r.b_low+.5));eq(y,r.y);let se=Math.sqrt(1/(r.a_low+.5)+1/(r.a_high+.5)+1/(r.b_low+.5)+1/(r.b_high+.5));eq(se,r.se);eq(+(Math.abs(y)/se>=1.96),+r.strong);for(let m of ms){let h=r.hull[m],sign=h.lo>1e-12?1:h.hi< -1e-12?-1:0;eq(sign,h.stable);eq(+(sign!==0&&Math.abs(y)>1e-12&&sign===Math.sign(y)),+h.stable_correct);if(r.pred[m]<h.lo-1e-10||r.pred[m]>h.hi+1e-10)throw Error("hull");checks++;}}
for(let [key,rows] of [["all",q.ledger],["strong",q.ledger.filter(r=>r.strong)],["sparse",q.sparse_ledger]]){let v=j.result[s][mode][key];eq(rows.length,v.n);let fs=group(rows,r=>r.f);eq(fs.length,v.forests);if(!rows.length)continue;
let z=fs.map(f=>{let g=group(f,r=>r.c),out={f:f[0].f};for(let m of ms)for(let k of ["mae","sign","stable","stable_correct"]){out[k+"_"+m]=mean(g.map(h=>mean(h.map(r=>metrics(r,m)[k]))));eq(out[k+"_"+m],v.by_forest.find(x=>x.forest===out.f)[k][m]);}return out});
for(let k of ["mae","sign","stable","stable_correct"]){for(let m of ms)eq(mean(z.map(x=>x[k+"_"+m])),v[k][m]);for(let [n,a,b] of [["BW","W","B"],["CA","A","C"],["DW","W","D"],["JA","A","J"]]){let d=z.map(x=>k==="mae"?x[k+"_"+a]-x[k+"_"+b]:x[k+"_"+b]-x[k+"_"+a]),c=v.contrasts[k+"_"+n];eq(mean(d),c.gain);eq(d.filter(x=>x>1e-12).length,c.positive);eq(d.filter(x=>x< -1e-12).length,c.negative);for(let i=0;i<z.length;i++)eq(mean(d.filter((_,ii)=>ii!==i)),c.leave_one.find(x=>x.forest===z[i].f).gain);}}
}}
if(error>1e-12)throw Error("readback "+error);return{row_checks:rowN,checks,error};
}
const [a,b,c]=process.argv.slice(2);fs.writeFileSync(c,JSON.stringify(audit(JSON.parse(fs.readFileSync(a)),JSON.parse(fs.readFileSync(b))),null,2)+'\n',{flag:'wx'});
