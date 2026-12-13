// G24b same-panel roster restriction diagnostic; no new ecological fit.
const {execFileSync}=require('child_process');
const refs=["2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645","2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645","d2c5cd72950225e32e5fd27b936d37399b3d9524","caf464699a79160e3d6e9415811e11c78ea821c1"],paths=["prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/traits.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json","prospective/held_forest_configuration_spine/G24_MULTIFOREST_ALLOCATION_WEIGHT_RESULT_20261213.json"];
const run=function run(field,traits,digit,prior){
const sum=a=>a.reduce((x,y)=>x+y,0),avg=a=>sum(a)/a.length,group=(a,k)=>{let m=new Map;for(let x of a){let z=k(x);if(!m.has(z))m.set(z,[]);m.get(z).push(x)}return m};
let checks=0,maxError=0;function ck(a,b){let e=Math.abs(a-b);checks++;maxError=Math.max(e,maxError);if(!Number.isFinite(e)||e>1e-9)throw Error("mismatch "+a+" "+b)}
function csv(s){let [h,...ls]=s.trim().split(/\r?\n/).map(x=>x.split(","));return ls.map(x=>Object.fromEntries(h.map((k,i)=>[k,x[i]])))}
const d=new Map(csv(field).filter(r=>r.method==="capture").map(r=>[r.forest+"|"+r.condition+"|"+r.species,r]));
const t=csv(traits).filter(r=>r.flag==="False"&&+r.AR>0&&+r.PF>0),logs=t.map(r=>[Math.log(+r.AR),Math.log(+r.PF)]),mu=[0,1].map(i=>avg(logs.map(r=>r[i]))),sd=[0,1].map(i=>Math.sqrt(avg(logs.map(r=>(r[i]-mu[i])**2))));
const maps={AR_PF:new Map(t.map((r,i)=>[r.species,{AR:[(logs[i][0]-mu[0])/sd[0]],PF:[(logs[i][1]-mu[1])/sd[1]]}])),digit_PF:new Map(Object.entries(JSON.parse(digit).full.scaled).map(([s,v])=>[s,{digit:[v[3],v[4]],PF:[v[1]]}]))};
function F(p,q,x){let m=sum(p.map((w,i)=>w*q[i])),center=x[0].map((_,j)=>sum(p.map((w,i)=>w*x[i][j]))),V=sum(p.map((w,i)=>w*sum(x[i].map((v,j)=>(v-center[j])**2))));if(m<1e-14||m>1-1e-14||V<1e-14)return 0;let c=center.map((z,j)=>sum(p.map((w,i)=>w*(q[i]-m)*(x[i][j]-z))));return sum(c.map(z=>z*z))/(m*(1-m)*V)}
function metric(a,b,taxa,T,ax){
 const get=k=>taxa.map(s=>{let r=d.get(k+"|"+s);if(!r)throw Error("missing "+k+"|"+s);let l=+r.low,h=+r.high/+r.effort_ratio;return [l+h,h/(l+h)]});
 let A=get(a),B=get(b),wa=A.map(r=>r[0]/sum(A.map(x=>x[0]))),wb=B.map(r=>r[0]/sum(B.map(x=>x[0]))),qa=A.map(r=>r[1]),qb=B.map(r=>r[1]),x=taxa.map(s=>T.get(s)[ax]);
 let aa=F(wa,qa,x),ab=F(wa,qb,x),ba=F(wb,qa,x),bb=F(wb,qb,x);let p=.5*(ba-aa+bb-ab),q=.5*(ab-aa+bb-ba);ck(p+q,bb-aa);return {p:Math.abs(p),q:Math.abs(q),delta:Math.abs(bb-aa),win:+(Math.abs(q)>Math.abs(p)+1e-12)}
}
function triples(a){let out=[];for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)for(let k=j+1;k<a.length;k++)out.push([a[i],a[j],a[k]]);return out}
function meanObj(z){return Object.fromEntries(["p","q","delta","win"].map(k=>[k,avg(z.map(x=>x[k]))]))}
function summarize(rows,axes){
 if(!rows.length)return null;
 const pairs=[...group(rows,r=>r.forestpair)].map(([id,v])=>({fa:v[0].fa,fb:v[0].fb,metrics:Object.fromEntries(axes.map(ax=>[ax,Object.fromEntries(["full","triple"].map(m=>[m,meanObj(v.map(r=>r.metrics[ax][m]))]))]))}));
 const forests=[...new Set(rows.flatMap(r=>[r.fa,r.fb]))];let metrics={};
 for(let ax of axes){metrics[ax]={};for(let m of ["full","triple"]){let x=meanObj(forests.map(f=>meanObj(pairs.filter(r=>r.fa===f||r.fb===f).map(r=>r.metrics[ax][m]))));metrics[ax][m]={...x,qShare:x.q/(x.p+x.q),diff:x.q-x.p}}}
 return {forests:forests.length,forestpairs:pairs.length,panels:rows.length,metrics}
}
const g=JSON.parse(prior),results={};for(let type of Object.keys(maps)){const T=maps[type],axes=type==="AR_PF"?["AR","PF"]:["digit","PF"];let rows=g.arms["capture_"+type+"_primary"].rows.filter(r=>r.taxa.length>=5).map(r=>{let sub=triples(r.taxa),metrics={};for(let ax of axes){let full=metric(r.a,r.b,r.taxa,T,ax);ck(full.p,Math.abs(r.metrics[ax].p));ck(full.q,Math.abs(r.metrics[ax].q));let vals=sub.map(s=>metric(r.a,r.b,s,T,ax));metrics[ax]={full,triple:meanObj(vals),triple_qShare_range:[Math.min(...vals.map(v=>v.p+v.q>0?v.q/(v.p+v.q):0)),Math.max(...vals.map(v=>v.p+v.q>0?v.q/(v.p+v.q):0))]}}return {a:r.a,b:r.b,fa:r.fa,fb:r.fb,forestpair:r.forestpair,taxa:r.taxa,nTriples:sub.length,metrics}});let s=summarize(rows,axes);for(let ax of axes)ck(s.metrics[ax].full.qShare,g.arms["capture_"+type+"_roster5"].summary[ax].qShare);const forests=[...new Set(rows.flatMap(r=>[r.fa,r.fb]))];results[type]={...s,total_triples:sum(rows.map(r=>r.nTriples)),rows,deletions:forests.map(f=>({forest:f,summary:summarize(rows.filter(r=>r.fa!==f&&r.fb!==f),axes)}))}}
return {checks,maxError,results}
};
console.log(JSON.stringify(run(...paths.map((p,i)=>execFileSync('git',['show',refs[i]+':'+p],{encoding:'utf8',maxBuffer:4194304}))),null,2));
