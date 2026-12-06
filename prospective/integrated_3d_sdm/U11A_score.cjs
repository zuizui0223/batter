// node prospective/integrated_3d_sdm/U11A_score.cjs from repo root
const fs=require('fs'),crypto=require('crypto');
const pins={
  "prey": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/italy_structure_prey.csv",
    "d6e819e43669fecc5228f585cda8e4e05a9ccd83"
  ],
  "obs": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/italy_passes.csv",
    "b188ea3a83c2b7b1e31a81047e2db252c237176e"
  ],
  "pred": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/species_predictions.csv",
    "9ca0541e9faf51282af946390ebbc21a1f17e098"
  ],
  "traits": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/traits.csv",
    "4918c802c8eced5472e6e6bf791ee597abd6973f"
  ],
  "old": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/resource_scores.csv",
    "64beb99e349a1cc9c65c97f9e761e13772af2e5d"
  ],
  "fruit": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_monthly_supply.csv",
    "fd688a96d29dea6def97737fb1dec7051285911f"
  ]
};
const raw={};for(const [k,[p,h]] of Object.entries(pins)){const b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==h)throw Error('pin '+k);raw[k]=b.toString('utf8');}
function run(raw){
const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length,assert=(x,m)=>{if(!x)throw Error(m)},norm=x=>x.trim().toLowerCase().replace(/\s+/g,"_");
function csv(s){const [h,...rr]=s.trim().split(/\r?\n/).map(l=>l.split(","));return rr.map(r=>{assert(r.length===h.length,"width");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
const prey=csv(raw.prey),obs=csv(raw.obs),pred=csv(raw.pred),traits=csv(raw.traits),old=csv(raw.old),fruit=csv(raw.fruit);
assert(prey.length===40&&obs.length===680&&sum(obs.map(r=>+r.passes))===1301&&sum(prey.map(r=>+r.Total_individuals))===1123,"source");
const plots=[...new Set(prey.map(r=>r.plot))].sort(),names=["barbastella_barbastellus","nyctalus_leisleri","pipistrellus_pipistrellus"],domains={};
for(const [d,cols] of Object.entries({wing:["AR","WL_N_m2"],PF:["PF"]})){let a=traits.filter(r=>cols.every(c=>+r[c]>0)),m=cols.map(c=>mean(a.map(r=>Math.log(+r[c])))),sd=cols.map((c,j)=>Math.sqrt(mean(a.map(r=>(Math.log(+r[c])-m[j])**2))));assert(a.length===(d==="wing"?57:67),"trait reference");domains[d]=Object.fromEntries(names.map(s=>{let r=a.find(x=>x.species===s);assert(!!r,"trait");return [s,cols.map((c,j)=>(Math.log(+r[c])-m[j])/sd[j])]}))}
let ps=plots.map(p=>{let lo=prey.find(r=>r.plot===p&&r.layer==="ground"),hi=prey.find(r=>r.plot===p&&r.layer==="canopy");let counts=names.map(s=>{let a=obs.filter(r=>r.plot===p&&r.exact_species==="True"&&norm(r.taxon)===s);assert(a.length===2,"pair");let l=+a.find(r=>r.layer==="ground").passes,h=+a.find(r=>r.layer==="canopy").passes;return {s,l,h,n:l+h}});return {p,lo,hi,counts}});
const audit={mass:0,decomposition:0,binomial:0,crps:0,total_invariance:0,prior_loss_replay:null,jensen_violation:0,simulated_FD:0};
const logit=q=>Math.log(q/(1-q)),expit=x=>1/(1+Math.exp(-x));
let setting=[{id:"primary",cut:1,beta:.5,pc:.5,train:5,base:"all",minTax:2,N:4096,seed:1118},{id:"seed_repeat",cut:1,beta:.5,pc:.5,train:5,base:"all",minTax:2,N:8192,seed:2269},{id:"cut5",cut:5,beta:.5,pc:.5,train:5,base:"all",minTax:2,N:4096,seed:1118},{id:"cut10",cut:10,beta:.5,pc:.5,train:5,base:"all",minTax:2,N:4096,seed:1118},{id:"beta1",cut:1,beta:1,pc:.5,train:5,base:"all",minTax:2,N:4096,seed:1118},{id:"pc025",cut:1,beta:.5,pc:.25,train:5,base:"all",minTax:2,N:4096,seed:1118},{id:"pc1",cut:1,beta:.5,pc:1,train:5,base:"all",minTax:2,N:4096,seed:1118},{id:"train10",cut:1,beta:.5,pc:.5,train:10,base:"all",minTax:2,N:4096,seed:1118},{id:"wing_base",cut:1,beta:.5,pc:.5,train:5,base:"wing",minTax:2,N:4096,seed:1118},{id:"three_taxa",cut:1,beta:.5,pc:.5,train:5,base:"all",minTax:3,N:4096,seed:1118}];
function fdsetup(species,domain){const X=species.map(s=>domains[domain][s]),mu=X[0].map((_,j)=>mean(X.map(r=>r[j]))),z=X.map(r=>r.map((v,j)=>v-mu[j])),n=z.length,T=mean(z.map(r=>sum(r.map(v=>v*v))));assert(T>0,"trait variance");
return function(q,check=false){let p=mean(q),B=0,W=0;for(let h=0;h<2;h++){let w=q.map(x=>(h?x:1-x)/n),v=sum(w);if(!v)continue;let m=mu.map((_,j)=>sum(z.map((r,i)=>w[i]*r[j]))/v);B+=v*sum(m.map(x=>x*x));if(check)W+=sum(z.map((r,i)=>w[i]*sum(r.map((x,j)=>(x-m[j])**2))))}if(check)audit.decomposition=Math.max(audit.decomposition,Math.abs(B+W-T));return B/T}
}
function rng(seed){return ()=>{seed=(seed+0x6D2B79F5)|0;let t=seed;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296}}
const lf=[0];for(let i=1;i<=2000;i++)lf[i]=lf[i-1]+Math.log(i);
function bin(n,p){let a=Array.from({length:n+1},(_,k)=>Math.exp(lf[n]-lf[k]-lf[n-k]+k*Math.log(p)+(n-k)*Math.log1p(-p))),z=sum(a),c=0;audit.binomial=Math.max(audit.binomial,Math.abs(z-1));return a.map(x=>(c+=x/z))}
function draw(c,u){let lo=0,hi=c.length-1;while(lo<hi){let m=(lo+hi)>>1;if(c[m]>=u)hi=m;else lo=m+1}return lo}
function summarize(vals,y){let a=vals.slice().sort((x,y)=>x-y),N=a.length,ma=mean(a.map(v=>Math.abs(v-y))),term=sum(a.map((v,i)=>v*(2*i-N+1)))/(N*N),crps=ma-term,q=p=>a[Math.floor(p*(N-1))];return {mean:mean(a),CRPS:crps,expected_abs:ma,lo:q(.05),hi:q(.95),covered:y>=q(.05)&&y<=q(.95)?1:0,width:q(.95)-q(.05)}}
let toy=[0,.1,.4,.5,1],ss=summarize(toy,.4),br=mean(toy.map(x=>Math.abs(x-.4)))-sum(toy.flatMap(x=>toy.map(y=>Math.abs(x-y))))/(2*toy.length**2);audit.crps=Math.abs(ss.CRPS-br);
let results=[],aggregates=[],support=[];
for(let sc of setting){const tr=names.map(s=>{let a=pred.find(r=>r.forest==="Apennines"&&r.split==="forest"&&+r.cutoff===sc.train&&r.model===sc.base&&r.species===s);assert(!!a,"frozen prediction");let w=[+a.rank_moth,+a.rank_fly],total=sum(w);assert(total>0,"diet");return {s,q:+a.pred_upper,w:w.map(x=>x/total)}}),wmean=[0,1].map(j=>mean(tr.map(x=>x.w[j])));const lr=ps.map(r=>["moths","flies"].map(c=>Math.log((+r.hi[c]+sc.pc)/(+r.lo[c]+sc.pc)))),pooled=[0,1].map(j=>mean(lr.map(r=>r[j]))),rng1=rng(sc.seed);let list=[],oldloss=[];
for(let i=0;i<ps.length;i++){let r=ps[i],all=r.counts.filter(x=>x.n>0),chosen=r.counts.filter(x=>x.n>=sc.cut);let v=Math.log((+r.hi.Total_individuals+sc.pc)/(+r.lo.Total_individuals+sc.pc)),H=+r.lo.Total_individuals+ +r.hi.Total_individuals;const dot=(a,b)=>sum(a.map((x,j)=>x*b[j]));let allq=Object.fromEntries(tr.map(x=>{let eta=logit(x.q);return [x.s,{B:x.q,V:expit(eta+sc.beta*v),M:expit(eta+sc.beta*dot(lr[i],wmean)),D:expit(eta+sc.beta*dot(lr[i],x.w)),F:expit(eta+sc.beta*dot(pooled,x.w))}]}));
if(all.length&&sc.id==="primary")oldloss.push(mean(all.map(x=>-((x.h/x.n)*Math.log(allq[x.s].D)+(x.l/x.n)*Math.log1p(-allq[x.s].D)))));
for(let a of tr){let q=a.q,h=(H+1)**sc.beta;let p=q*h/(q*h+(1-q)*h);audit.total_invariance=Math.max(audit.total_invariance,Math.abs(p-q))}
if(chosen.length<sc.minTax)continue;
let names=chosen.map(x=>x.s),fd=Object.fromEntries(Object.keys(domains).map(d=>[d,fdsetup(names,d)])),y=chosen.map(x=>x.h/x.n),ob=Object.fromEntries(Object.keys(fd).map(d=>[d,fd[d](y,true)])),U=Array.from({length:sc.N},()=>chosen.map(()=>rng1())),model={};
for(let m of ["B","V","M","D","F"]){let q=chosen.map(x=>allq[x.s][m]),cdf=chosen.map((x,j)=>bin(x.n,q[j])),sims=U.map(a=>a.map((u,j)=>draw(cdf[j],u)/chosen[j].n));model[m]={};
for(let d of Object.keys(fd)){let p=fd[d](q,true),v=sims.map(x=>fd[d](x)),s=summarize(v,ob[d]);model[m][d]={FD_of_mean:p,point_AE:Math.abs(p-ob[d]),predictive_mean_AE:Math.abs(s.mean-ob[d]),...s};audit.simulated_FD+=v.length}}
const layerShare=c=>(+r.hi[c]+sc.pc)/(+r.hi[c]+ +r.lo[c]+2*sc.pc);
let x={setting:sc.id,plot:r.p,taxa:names,n:names.length,counts:chosen.map(r=>[r.l,r.h]),total:sum(chosen.map(x=>x.n)),resource_total:H,resource_log_ratio:v,resource_order_separation:Math.abs(layerShare("moths")-layerShare("flies")),observed:ob,model};list.push(x);results.push(x)}
if(sc.id==="primary"){let ref=old.find(r=>r.cutoff==="5"&&r.beta==="0.5"&&r.scenario==="plot_prey");audit.prior_loss_replay=Math.abs(mean(oldloss)- +ref.logloss);assert(oldloss.length===19&&audit.prior_loss_replay<1e-8,"old replay")}
support.push({setting:sc.id,plots:list.length,taxa:[...new Set(list.flatMap(r=>r.taxa))],captures:sum(list.map(r=>r.total)),two_taxa:list.filter(r=>r.n===2).length,three_taxa:list.filter(r=>r.n===3).length});
if(list.length)for(let d of Object.keys(domains)){let metrics=Object.fromEntries(["B","V","M","D","F"].map(m=>[m,Object.fromEntries(["FD_of_mean","point_AE","predictive_mean_AE","mean","CRPS","expected_abs","covered","width"].map(k=>[k,mean(list.map(r=>r.model[m][d][k]))]))]));aggregates.push({setting:sc.id,domain:d,plots:list.length,observed:mean(list.map(r=>r.observed[d])),metrics})}
}
assert(audit.decomposition<1e-10&&audit.binomial<1e-9&&audit.crps<1e-12&&audit.total_invariance<1e-12,"audit");return {status:"FROZEN_LOCAL_RESOURCE_FD_DIAGNOSTIC_NO_PROMOTION",settings:setting,support,aggregates,results,audit,fruit_source:{rows:fruit.length,columns:Object.keys(fruit[0]),note:"Monthly supply only; no species-month-stratum capture join."},notes:"Archived forecasts; no fit. Conditional replicate count FD under independent binomial model, not actual use. Source one landscape and three taxa; no operational map."}
}
console.log(JSON.stringify(run(raw),null,2));
