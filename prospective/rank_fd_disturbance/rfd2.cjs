const fs=require('node:fs'),crypto=require('node:crypto');
function run(field,trait){
const csv=s=>{let [h,...r]=s.trim().split(/\r?\n/).map(x=>x.split(","));return r.map((a,i)=>{if(a.length!==h.length)throw Error("width "+i);return Object.fromEntries(h.map((k,j)=>[k,a[j]]))})};
const rows=csv(field),T=new Map(csv(trait).map(x=>[x.species,x]));const assert=(x,s)=>{if(!x)throw Error(s)};const sum=x=>x.reduce((a,b)=>a+b,0),mean=x=>x.length?sum(x)/x.length:null;
assert(rows.length===244&&T.size===134&&new Set(rows.map(x=>[x.method,x.forest,x.species].join("|"))).size===244,"source");assert(rows.every(x=>+x.low>=0&&+x.high>=0&&+x.effort_ratio>0),"counts");
const group=(v,f)=>{let z=new Map;for(const x of v){let k=f(x);if(!z.has(k))z.set(k,[]);z.get(k).push(x)}return z};
let seed=120901;function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed+.5)/4294967296}function shuffle(v){let a=v.slice();for(let i=a.length-1;i>0;i--){let j=Math.floor(rand()*(i+1));[a[i],a[j]]=[a[j],a[i]]}return a}
function st(obs,nu){return {obs,null:mean(nu),p:(1+nu.filter(x=>x>=obs-1e-12).length)/(nu.length+1),null95:[.025,.975].map(p=>nu.slice().sort((a,b)=>a-b)[Math.floor(p*(nu.length-1))])}}
const sig=y=>1/(1+Math.exp(-y));const pos=(v,k)=>v&&v[k]!==""&&Number.isFinite(+v[k])&&+v[k]>0;
function q(r,cap,raw){const l=+r.low,h=+r.high,e=+r.effort_ratio,k=Math.min(l+h,cap)/(l+h);return raw?(h/e)/(l+h/e):sig(Math.log((h*k+.5)/(l*k+.5))-Math.log(e))}
function score(x,q){let n=x.length,d=x[0].length,m=Array.from({length:d},(_,j)=>mean(x.map(v=>v[j]))),ds=x.map(v=>mean(v.map((u,j)=>(u-m[j])**2))),V=mean(ds),qb=mean(q);if(V<1e-12)return null;let E=mean(q.map((u,i)=>(u-qb)*ds[i]))/V;let loss=(side)=>{let w=q.map(u=>1-.5*(side==="upper"?u:1-u)),R=mean(w),mu=Array.from({length:d},(_,j)=>sum(w.map((v,i)=>v*x[i][j]))/sum(w)),vp=sum(w.map((v,i)=>v*mean(x[i].map((u,j)=>(u-mu[j])**2))))/sum(w);return {loss:100*(1-vp/V),mass:R}};return{E,upper:loss("upper"),lower:loss("lower")}}
function analyze(method,cols,cut,cap,raw,subset=null){
const vals=r=>cols.map(k=>Math.log(+T.get(r.species)[k]));let rr=rows.filter(r=>r.method===method&&+r.low+ +r.high>=cut&&cols.every(k=>pos(T.get(r.species),k))&&(!subset||subset.includes(r.forest)));
let panels=[...group(rr,r=>r.forest)].filter(([a,v])=>v.length>=5).sort(([a],[b])=>a.localeCompare(b));let sp=[...new Set(panels.flatMap(([a,v])=>v.map(r=>r.species)))].sort();let lookup=new Map(sp.map((s,i)=>[s,i]));let xx=sp.map(s=>vals({species:s}));let d=cols.length;if(!xx.length)return {stop:"no trait-covered panels",panels:0};
let mu=Array.from({length:d},(_,j)=>mean(xx.map(x=>x[j]))),sd=Array.from({length:d},(_,j)=>Math.sqrt(mean(xx.map(x=>(x[j]-mu[j])**2))));assert(sd.every(v=>v>0),"global variance");xx=xx.map(x=>x.map((v,j)=>(v-mu[j])/sd[j]));
let pp=panels.map(([forest,v])=>({forest,ids:v.map(r=>lookup.get(r.species)),q:v.map(r=>q(r,cap,raw)),source:v[0].source}));
let ledger=pp.map(p=>({forest:p.forest,n:p.ids.length,source:p.source,...score(p.ids.map(i=>xx[i]),p.q)}));assert(ledger.every(r=>Number.isFinite(r.E)),"variance");
const out={method,cols,cut,cap:Number.isFinite(cap)?cap:null,raw,subset,panels:pp.length,species:sp.length,rows:sum(pp.map(p=>p.ids.length)),ledger};
if(pp.length<3){out.stop="fewer than 3 panels";return out}
const obs=mean(ledger.map(r=>r.E)),ids=sp.map((_,i)=>i),genus=[...group(ids,i=>sp[i].split("_")[0]).values()].filter(a=>a.length>1);let nu=[],ng=[],np=[];let skipped={global:0,genus:0,panel:0};
for(let b=0;b<4999;b++){
let perm=shuffle(ids),g=ids.slice();for(const a of genus){let p=shuffle(a);a.forEach((id,j)=>g[id]=p[j])}
const calc=ix=>pp.map(p=>score(p.ids.map(i=>xx[ix[i]]),p.q)?.E);
const a=calc(perm),c=calc(g),e=pp.map(p=>score(p.ids.map(i=>xx[i]),shuffle(p.q))?.E);
if(a.every(Number.isFinite))nu.push(mean(a));else skipped.global++;
if(c.every(Number.isFinite))ng.push(mean(c));else skipped.genus++;
if(e.every(Number.isFinite))np.push(mean(e));else skipped.panel++;
}
return {...out,E:obs,upper_loss:mean(ledger.map(r=>r.upper.loss)),lower_loss:mean(ledger.map(r=>r.lower.loss)),upper_mass:mean(ledger.map(r=>r.upper.mass)),positive_panels:ledger.filter(r=>r.E>0).length,weighted_E:sum(ledger.map(r=>r.E*r.n))/sum(ledger.map(r=>r.n)),leave_panel:Object.fromEntries(ledger.map(r=>[r.forest,mean(ledger.filter(x=>x!==r).map(x=>x.E))])),global:st(obs,nu),genus:st(obs,ng),panel:st(obs,np),movable_genus:sum(genus.map(x=>x.length)),skipped}}
let result={audit:{rows:rows.length,traits:T.size},arms:{}};
const neo=["BDFFP","RioDoce","Amana","Catuaba","Nouragues"];
for(const m of ["capture","acoustic"]){for(const [name,cols,cut,cap,raw,sub] of [["primary",["analysis_mass_g"],5,30,false,null],["min10",["analysis_mass_g"],10,30,false,null],["uncapped",["analysis_mass_g"],5,Infinity,false,null],["raw",["analysis_mass_g"],5,30,true,null],["neo",["analysis_mass_g"],5,30,false,neo],["wl",["WL_N_m2"],5,30,false,null],["ARPF",["AR","PF"],5,30,false,null]])result.arms[m+"_"+name]=analyze(m,cols,cut,cap,raw,sub)}
let keys=["capture_primary","acoustic_primary"].filter(k=>result.arms[k].global).sort((a,b)=>result.arms[a].global.p-result.arms[b].global.p);let last=0;for(let i=0;i<keys.length;i++){let a=result.arms[keys[i]];last=Math.max(last,Math.min(1,(keys.length-i)*a.global.p));a.global.holm=last}
return result
}
const paths=process.argv.slice(2);if(paths.length!==2)throw Error('field.csv traits.csv');const expected=['2dac5d8d083a439cba08b5c4493032068f87f328','4918c802c8eced5472e6e6bf791ee597abd6973f'];const v=paths.map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')!==expected[i])throw Error('source blob');return b.toString('utf8')});console.log(JSON.stringify(run(...v),null,2));
