// Reproduce with pinned field_inventory.csv and salto_food_types.csv; see EXTERNAL_PROTOCOL.md.
function run(csv,dietcsv){
const parse=s=>{let l=s.trim().split(/\r?\n/),h=l.shift().split(",");return l.map(r=>{let v=r.split(",");if(v.length!==h.length)throw Error("CSV width");return Object.fromEntries(h.map((k,i)=>[k,v[i]]))})};
const C=["platyrrhinus_helleri","vampyriscus_brocki","uroderma_bilobatum","artibeus_planirostris","artibeus_lituratus","artibeus_obscurus"],U=["rhinophylla_pumilio","carollia_castanea","sturnira_tildae","carollia_perspicillata"],all=[...C,...U],A=["artibeus_lituratus","artibeus_obscurus"],T="carollia_perspicillata",excluded=["Amana","SaltoMorato","PedrasGrandes"];
const avg=x=>x.reduce((a,b)=>a+b,0)/x.length,vari=x=>x.reduce((s,z)=>s+(z-avg(x))**2,0)/(x.length-1);
const d=parse(csv).filter(r=>r.method==="capture"&&!excluded.includes(r.forest)).map(r=>({...r,low:+r.low,high:+r.high,effort_ratio:+r.effort_ratio,records:+r.records}));
if(d.some(r=>!Number.isInteger(r.low)||!Number.isInteger(r.high)||r.low<0||r.high<0||r.records!==r.low+r.high||!(r.effort_ratio>0)))throw Error("counts");
const dp=parse(dietcsv),food={};
for(const sp of Object.keys(dp[0]).filter(k=>k!=="plant_type")){
let m={},unknown=0,total=0;for(const q of dp){let n=+q[sp];if(!Number.isInteger(n)||n<0)throw Error("diet count");total+=n;let g=q.plant_type.split("_")[0];if(/^Sp\d+$/i.test(g))unknown+=n;else m[g]=(m[g]||0)+n;}
let named=total-unknown,prop=Object.fromEntries(Object.entries(m).filter(([k,n])=>n>0).map(([k,n])=>[k,n/named]));food[sp]={total,unknown,named,effective_genera:named?Math.exp(-Object.values(prop).reduce((s,p)=>s+p*Math.log(p),0)):null,genus_proportions:prop};
}
function arm(cut,omit=null){
const rows=d.filter(r=>r.records>=cut&&r.forest!==omit),panels=new Map();
for(let r of rows){let k=r.forest+"|"+r.condition;if(!panels.has(k))panels.set(k,new Map());let p=panels.get(k);if(p.has(r.species))throw Error("duplicate");p.set(r.species,{...r,y:Math.log((r.high+.5)/(r.low+.5)),v:1/(r.high+.5)+1/(r.low+.5)});}
function contrast(coefs){const by=new Map();for(const [k,m] of panels){const species=Object.keys(coefs);if(!species.every(s=>m.has(s)))continue;let x=species.map(s=>m.get(s));if(!x.every(r=>Math.abs(r.effort_ratio-x[0].effort_ratio)<1e-9))throw Error("effort mismatch");if(Math.abs(Object.values(coefs).reduce((a,b)=>a+b,0))>1e-10)throw Error("contrast closure");let z={condition:x[0].condition,logodds:species.reduce((s,k)=>s+coefs[k]*m.get(k).y,0),v:species.reduce((s,k)=>s+coefs[k]**2*m.get(k).v,0),counts:x.map(r=>({species:r.species,low:r.low,high:r.high}))};if(!by.has(x[0].forest))by.set(x[0].forest,[]);by.get(x[0].forest).push(z);}
let forest=[...by].map(([forest,a])=>({forest,logodds:avg(a.map(r=>r.logodds)),v:avg(a.map(r=>r.v)),conditions:a}));return {n:forest.length,forest,observed_variance:forest.length>=3?vari(forest.map(r=>r.logodds)):null,sampling_variance:forest.length>=3?avg(forest.map(r=>r.v)):null,excess:forest.length>=3?vari(forest.map(r=>r.logodds))-avg(forest.map(r=>r.v)):null};}
const pairs=[];for(let i=0;i<all.length;i++)for(let j=i+1;j<all.length;j++){const a=all[i],b=all[j],q=contrast({[a]:1,[b]:-1});if(q.n>=3)pairs.push({a,b,group:C.includes(a)===C.includes(b)?"within":"cross",...q});}
const means={};for(const g of ["cross","within"]){let z=pairs.filter(p=>p.group===g);means[g]={n:z.length,observed:z.length?avg(z.map(p=>p.observed_variance)):null,excess:z.length?avg(z.map(p=>p.excess)):null};}
const triple=contrast({[A[0]]:.5,[A[1]]:.5,[T]:-1});
// restrict canopy-anchor contrast to exactly the triple's condition-level support
const allowed=new Set(triple.forest.flatMap(f=>f.conditions.map(c=>f.forest+"|"+c.condition)));let keep=[...panels];for(let [k] of keep)if(!allowed.has(k))panels.delete(k);
const anchor=contrast({[A[0]]:1,[A[1]]:-1});
panels.clear();for(let [k,v] of keep)panels.set(k,v);
const foodJoin=Object.entries(food).filter(([s])=>!A.includes(s)).map(([s,f])=>({species:s,...f,...contrast({[A[0]]:.5,[A[1]]:.5,[s]:-1})})).filter(x=>x.n>=3);
return {cut,omit,means,pairs,triple,anchor,foodJoin,foodAssociation:foodJoin.length>=5?"NOT_COMPUTED_REQUIRES_SEPARATE_FROZEN_ESTIMAND":"SUPPORT_STOP"};
}
const arms=[arm(5),arm(10)],forest=[...new Set(arms[0].pairs.flatMap(p=>p.forest.map(f=>f.forest)))];const loo=forest.map(f=>{let x=arm(5,f);return {omit:f,means:x.means,triple:{n:x.triple.n,excess:x.triple.excess},anchor:{n:x.anchor.n,excess:x.anchor.excess}}});return {excluded,food,arms,loo,limits:"Exploratory same-taxon cross-forest variation; pair support differs and pairs share species. No local fruit quantities/heights; independent diet archive not paired with forest resources. No calibrated inference. Source raw captures not independent individuals."};
}
if(require.main===module){const fs=require("fs");const [a,b]=process.argv.slice(2);console.log(JSON.stringify(run(fs.readFileSync(a,"utf8"),fs.readFileSync(b,"utf8")),null,2));}
module.exports=run;
