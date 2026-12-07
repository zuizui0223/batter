// Run from repository root
import fs from 'node:fs';import crypto from 'node:crypto';const paths=["prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/el_assembly_redistribution_primary.json","prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/el_assembly_redistribution_sensitivity.json"],pins=["bf1ff353896ffe2304fb6722bcc7aeeaf790d526","2d0ee3802a6ed25396ed4b13cd109588dafd6935"];const docs=paths.map((p,i)=>{let b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex')!==pins[i])throw Error('input mismatch');return JSON.parse(b.toString('utf8'))});
function run(primary,sensitivity){
const sum=(a,f=x=>x)=>a.reduce((s,x)=>s+f(x),0),out=[],checks={observed:0,draws:0,maxReplay:0,maxClosure:0};
const panel=new Map(primary.audit.map(x=>[x.land+"|"+x.id,x.effort]));
const source=primary.results.filter(x=>x.setting.mode==="effort"&&x.setting.cut===1&&x.setting.cap===null&&x.kind==="primary");
const cap=(v,n)=>{let t=sum(v);if(!n||t<=n)return v.slice();let q=v.map(x=>x*n/t),r=q.map(Math.floor),order=q.map((_,i)=>i).sort((i,j)=>(q[j]-r[j])-(q[i]-r[i])||i-j);for(let i=0;i<n-sum(r);){/* handled below */break}let left=n-sum(r);for(let i=0;i<left;i++)r[order[i]]++;return r};
function stats(A,B,gi,ng,ea,eb){let na=0,nb=0,sa=0,la=0,ga=new Float64Array(ng),gb=new Float64Array(ng);for(let i=0;i<A.length;i++){let u=A[i][0]/ea[0],v=A[i][1]/ea[1],w=B[i][0]/eb[0],z=B[i][1]/eb[1],a=u+v,b=w+z;na+=a;nb+=b;sa+=Math.sqrt(a*b);la+=Math.sqrt(u*w)+Math.sqrt(v*z);ga[gi[i]]+=a;gb[gi[i]]+=b}let gn=0;for(let i=0;i<ng;i++)gn+=Math.sqrt(ga[i]*gb[i]);let d=Math.sqrt(na*nb);if(!(d>0))throw Error("zero denominator");let G=1-gn/d,S=(gn-sa)/d,V=(sa-la)/d,T=1-la/d,C=1-sa/d;checks.maxClosure=Math.max(checks.maxClosure,Math.abs(G+S+V-T));if(Math.min(G,S,V)<-1e-10||checks.maxClosure>1e-10)throw Error("closure");return {G:Math.max(0,G),S:Math.max(0,S),V:Math.max(0,V),C:Math.max(0,C),T:Math.max(0,T)}}
for(const [cut,c] of [[1,null],[10,null],[1,30]]){
let seed=20261207;const rng=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return(seed+.5)/4294967296};
for(const x of source){
let rows=x.rows.filter(r=>sum(r.a)+sum(r.b)>=cut).map(r=>({s:r.s,a:cap(r.a,c),b:cap(r.b,c)}));
let A=rows.map(r=>r.a),B=rows.map(r=>r.b),nA=sum(A,v=>sum(v)),nB=sum(B,v=>sum(v));
const old=cut===1&&c===null?x:sensitivity.results.find(y=>y.land===x.land&&y.a===x.a&&y.b===x.b&&y.setting.cut===cut&&y.setting.cap===c);
if(!old)throw Error("missing old");
if(nA!==old.counts[0]||nB!==old.counts[1])throw Error("count replay");
if(nA===0||nB===0){if(!old.stop)throw Error("stop mismatch");out.push({land:x.land,a:x.a,b:x.b,cut,cap:c,counts:[nA,nB],stop:"empty panel"});continue}
const ea=panel.get(x.land+"|"+x.a),eb=panel.get(x.land+"|"+x.b),g=[...new Set(rows.map(r=>r.s.split("_")[0]))],gi=rows.map(r=>g.indexOf(r.s.split("_")[0])),obs=stats(A,B,gi,g.length,ea,eb);
for(const k of ["G","S","V","T"]){checks.maxReplay=Math.max(checks.maxReplay,Math.abs(obs[k]-old.obs[k]));checks.observed++}if(checks.maxReplay>1e-10)throw Error("observed replay");
const pool=A.map((r,i)=>[r[0]+B[i][0],r[1]+B[i][1]]),at=[sum(A,r=>r[0]),sum(A,r=>r[1])],pt=[sum(pool,r=>r[0]),sum(pool,r=>r[1])],aa=A.map(()=>[0,0]),bb=B.map(()=>[0,0]),sim={G:[],S:[],V:[],C:[],T:[],CV:[]};
for(let j=0;j<4999;j++){
for(let k=0;k<2;k++){let rem=pt[k],quota=at[k];for(let i=0;i<pool.length;i++){let v=pool[i][k],n=0;for(let z=0;z<v;z++){if(quota===rem){n+=v-z;quota-=v-z;rem-=v-z;break}if(quota===0){rem-=v-z;break}if(rng()<quota/rem){quota--;n++}rem--}aa[i][k]=n;bb[i][k]=v-n}if(quota!==0||rem!==0)throw Error("margins")}
let q=stats(aa,bb,gi,g.length,ea,eb);for(const k of ["G","S","V","C","T"])sim[k].push(q[k]);sim.CV.push(q.C-q.V);checks.draws++}
function summary(v,o){let z=v.slice().sort((a,b)=>a-b),mean=sum(v)/v.length;return{mean,lo:z[Math.floor((z.length-1)*.025)],hi:z[Math.floor((z.length-1)*.975)],tail:(1+v.filter(x=>x>=o-1e-12).length)/(v.length+1),excess:o-mean}}
const reference=Object.fromEntries(["G","S","V","C","T"].map(k=>[k,summary(sim[k],obs[k])]));reference.CV=summary(sim.CV,obs.C-obs.V);
out.push({land:x.land,a:x.a,b:x.b,cut,cap:c,counts:[nA,nB],species:rows.length,obs,reference});
}
}
return {checks,results:out}
}
console.log(JSON.stringify(run(...docs),null,2));
