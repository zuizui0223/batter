// Run from repo root: node prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/multilayer_count_null.mjs
import fs from 'node:fs';
import crypto from 'node:crypto';
const paths=["prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/southern_tables.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_captures.csv","prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/bdffp_2020_complete_rows.csv","prospective/el_vertical_niche_turnover/same_strategy_forest/reported_strategy.csv"], blobs=["2bea0e78993fc2fefaf269cb7d14d02663ec6e2f","a95e516c7bb4d636f90badce91aab150e71ffb05","712c32c404136bc0ae97258c4b80d211a9ba9f32","c318e7d4c4c4c35285f993d8025943d253427739"];
const data=paths.map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex')!==blobs[i])throw Error('source mismatch '+p);return b.toString('utf8')});
function run(csvs){
const parse=s=>{let [h,...ls]=s.trim().split(/\r?\n/),k=h.split(",");return ls.map(l=>Object.fromEntries(l.split(",").map((v,i)=>[k[i],v])))};
const [south,salto,bd,strats]=csvs.map(parse),S=new Map(strats.filter(x=>x.split_source==="False").map(x=>[x.species,[x.foraging_stratum,x.dphy_plant,x.dphy_vertebrate,x.dphy_invertebrate].join("|")]));
const rows=[],add=(forest,panel,sp,c)=>rows.push({id:rows.length,forest,panel:forest+"|"+panel,sp,c,n:c.reduce((a,b)=>a+b,0),strategy:S.get(sp)||null});
for(const x of south)add(x.forest,"pooled",x.species,[+x.low,+x.middle,+x.high]);for(const x of salto)add("SaltoMorato","pooled",x.species,[+x.low,+x.middle,+x.high]);
for(const x of bd){if(!["CF","F"].every(h=>["U","LM","UM","SC"].reduce((s,k)=>s+ +x[h+"_"+k],0)===+x[h+"_total"]))continue;for(const h of ["CF","F"])add("BDFFP",h,x.species,[+x[h+"_U"],+x[h+"_LM"]+ +x[h+"_UM"],+x[h+"_SC"]])}
const sum=(a,f)=>a.reduce((s,x)=>s+f(x),0),avg=(a,f)=>sum(a,f)/a.length,group=(a,key)=>{let m=new Map();for(const x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};const X=[[-.5,0,.5],[-1/3,2/3,-1/3]];
function logprob(A,C){let l=X[0].map((x,j)=>A*x+C*X[1][j]),m=Math.max(...l),z=m+Math.log(sum(l,x=>Math.exp(x-m)));return l.map(x=>x-z)}
function fit(tr,model){
const forestWeights=new Map([...group(tr,x=>x.forest)].map(([k,g])=>[k,100/sum(g,x=>Math.min(x.n,30))]));
const D=tr.map(x=>({...x,w:Math.min(x.n,30)*forestWeights.get(x.forest),y:x.c.map(v=>v/x.n),a:0,b:0}));let coords=[];
for(const [key,g] of group(D,x=>x.panel))for(let ax=0;ax<2;ax++)coords.push({key,kind:"panel",ax,g,v:0,pen:.01});
for(const [key,g] of group(D,x=>x.sp))for(let ax=0;ax<2;ax++)if(model==="both"||ax===0)coords.push({key,kind:"species",ax,g,v:0,pen:1});
const rowloss=(r,d=0,ax=0)=>-r.w*sum(logprob(r.a+(ax===0?d:0),r.b+(ax===1?d:0)).map((v,i)=>v*r.y[i]),x=>x);
function grad(c){let g=c.pen*c.v,h=c.pen,xx=X[c.ax];for(const r of c.g){let pr=logprob(r.a,r.b).map(Math.exp),mu=sum(pr.map((p,i)=>p*xx[i]),x=>x),target=sum(r.y.map((p,i)=>p*xx[i]),x=>x);g+=r.w*(mu-target);h+=r.w*(sum(pr.map((p,i)=>p*xx[i]*xx[i]),x=>x)-mu*mu)}return[g,h]}
let it=0,maxg=Infinity;for(;it<5000;it++){for(const c of coords){let [g,h]=grad(c);if(Math.abs(g)<1e-9)continue;let d=Math.max(-3,Math.min(3,-g/h)),old=sum(c.g,r=>rowloss(r))+.5*c.pen*c.v*c.v;
for(let back=0;back<30;back++){let z=sum(c.g,r=>rowloss(r,d,c.ax))+.5*c.pen*(c.v+d)**2;if(z<=old+1e-11){c.v+=d;for(const r of c.g)if(c.ax===0)r.a+=d;else r.b+=d;break}d*=.5;}}
maxg=Math.max(...coords.map(c=>Math.abs(grad(c)[0])));if(maxg<1e-7)break}
if(!Number.isFinite(maxg)||maxg>2e-5)throw Error("fit convergence failed "+maxg);
const prob=new Map(D.map(r=>[r.id,logprob(r.a,r.b).map(Math.exp)]));for(const p of prob.values())if(Math.abs(sum(p,x=>x)-1)>1e-10)throw Error("invalid probabilities");
return {prob,it,maxg};
}
const lf=[0];for(let i=1;i<=10000;i++)lf[i]=lf[i-1]+Math.log(i);
function cdf(n,p){let q=1-p,a=new Float64Array(n+1);if(p===0){a.fill(1);return a}if(p===1){a[n]=1;return a}let s=0;for(let k=0;k<=n;k++){s+=Math.exp(lf[n]-lf[k]-lf[n-k]+k*Math.log(p)+(n-k)*Math.log(q));a[k]=s}for(let k=0;k<=n;k++)a[k]/=s;a[n]=1;return a;}
function draw(a,u){let lo=0,hi=a.length-1;while(lo<hi){let m=(lo+hi)>>1;if(a[m]>=u)hi=m;else lo=m+1}return lo}
function rng(seed){let z=seed>>>0;return()=>{z=(Math.imul(z,1664525)+1013904223)>>>0;return (z+.5)/4294967296}}
const axis=c=>[Math.log((c[2]+.5)/(c[0]+.5)),Math.log(c[1]+.5)-.5*Math.log((c[0]+.5)*(c[2]+.5))];
function diagnostic(cut,clean){
let D=rows.filter(x=>x.n>=cut&&x.strategy&&(!clean||x.forest!=="PedrasGrandes")),pairGroups=new Map();
for(const [key,g] of group(D,x=>x.panel+"|"+x.strategy)){g.sort((a,b)=>a.sp.localeCompare(b.sp));for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){let a=g[i],b=g[j],k=a.sp+"|"+b.sp;if(!pairGroups.has(k))pairGroups.set(k,[]);pairGroups.get(k).push({a:a.id,b:b.id,forest:a.forest,panel:a.panel,key:k})}}
for(const [k,g] of pairGroups)if(new Set(g.map(x=>x.forest)).size<2)pairGroups.delete(k);
const pairs=[...pairGroups.values()].flat(),scoring=[];
for(const [key,g] of pairGroups){let byForest=group(g,x=>x.forest);for(const [f,targets] of byForest){let others=[...byForest.entries()].filter(([k])=>k!==f).map(([k,v])=>v);scoring.push({f,key,targets,others})}}
const blocks=[...group(scoring,x=>x.f).values()],ids=new Set(pairs.flatMap(x=>[x.a,x.b]));
function score(counts){let axs=new Map([...ids].map(id=>[id,axis(counts.get(id))])),pax=r=>axs.get(r.a).map((x,i)=>x-axs.get(r.b)[i]),stat=blocks.map(g=>avgVec(g.map(s=>{let pred=avgVec(s.others.map(v=>avgVec(v.map(pax))));return avgVec(s.targets.map(r=>{let o=pax(r);return [o[0]**2/2,(o[0]-pred[0])**2/2,o[1]**2*2/3,(o[1]-pred[1])**2*2/3]}))})));let [zA,tA,zC,tC]=avgVec(stat);return {zero_position:zA,transfer_position:tA,zero_shape:zC,transfer_shape:tC,position_gain:zA-tA,shape_excess:tC-zC,axis_gain_difference:(zA-tA)+(tC-zC)};}
function avgVec(v){return v[0].map((_,i)=>avg(v,x=>x[i]))}
const observed=score(new Map(D.map(x=>[x.id,x.c])));
const sims=[];
for(const model of ["both","position"]){const f=fit(D,model),R=rng(20261207), reps=4999;
let samplers=D.filter(x=>ids.has(x.id)).map(x=>{let p=f.prob.get(x.id),first=cdf(x.n,p[0]),second=new Map(),cond=p[1]/(p[1]+p[2]);return {id:x.id,n:x.n,first,second,cond,p}});
let samples={position_gain:[],shape_excess:[],axis_gain_difference:[]};
for(let j=0;j<reps;j++){let cs=new Map();for(const s of samplers){let lo=draw(s.first,R()),rem=s.n-lo;if(!s.second.has(rem))s.second.set(rem,cdf(rem,s.cond));let mi=draw(s.second.get(rem),R());cs.set(s.id,[lo,mi,rem-mi])}let v=score(cs);for(const k of Object.keys(samples))samples[k].push(v[k]);}
let summary={};for(const [k,v] of Object.entries(samples)){let x=[...v].sort((a,b)=>a-b),q=p=>x[Math.floor((x.length-1)*p)];summary[k]={mean:avg(x,z=>z),median:q(.5),q025:q(.025),q975:q(.975),observed:observed[k],upper_tail:(1+x.filter(z=>z>=observed[k]-1e-12).length)/(reps+1),lower_tail:(1+x.filter(z=>z<=observed[k]+1e-12).length)/(reps+1)}}
sims.push({model,reps,seed:20261207,fit_iterations:f.it,max_gradient:f.maxg,summary,fitted_rows:D.map(x=>({id:x.id,forest:x.forest,panel:x.panel,species:x.sp,n:x.n,counts:x.c,p:f.prob.get(x.id)}))})}
return{cut,clean,rows:D.length,used_rows:ids.size,pairs:pairGroups.size,pair_panels:pairs.length,forests:blocks.length,observed,sims}
}
return {method:"Ridge static species log-odds axes plus panel common offsets; conditional nominal multinomial, direct-pair transfer and equal forest scoring; retrospective plug-in reference.",results:[diagnostic(5,false),diagnostic(10,false),diagnostic(5,true),diagnostic(10,true)]}
}
console.log(JSON.stringify(run(data),null,2));
