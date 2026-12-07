// Run from repo root: node prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/italy_resource_structure.mjs
import fs from 'node:fs';
import crypto from 'node:crypto';
const paths=["prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/italy_passes.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/italy_structure_prey.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/resource_roster.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/species_predictions.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/resource_scores.csv"], blobs=["b188ea3a83c2b7b1e31a81047e2db252c237176e","d6e819e43669fecc5228f585cda8e4e05a9ccd83","72c9d8e20b659befe1afc41285a42ac7649e22c0","9ca0541e9faf51282af946390ebbc21a1f17e098","64beb99e349a1cc9c65c97f9e761e13772af2e5d"];
const data=paths.map((p,i)=>{let b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex')!==blobs[i])throw Error('input mismatch '+p);return b.toString('utf8')});
function run(inputs){
const parse=s=>{let [h,...ls]=s.trim().split(/\r?\n/),k=h.split(",");return ls.map(l=>{let v=l.split(",");if(v.length!==k.length)throw Error("csv width");return Object.fromEntries(k.map((x,i)=>[x,v[i]]))})},[bat,env,roster,pred,reported]=inputs.map(parse);
const sum=(a,f=x=>x)=>a.reduce((s,x)=>s+f(x),0),mean=(a,f=x=>x)=>sum(a,f)/a.length,group=(a,key)=>{let m=new Map();for(const x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},logit=p=>Math.log(p/(1-p)),sigmoid=x=>1/(1+Math.exp(-x));
const species=roster.filter(x=>+x.cutoff===5).map(x=>x.species).sort(),W=new Map(roster.filter(x=>+x.cutoff===5).map(x=>[x.species,[+x.moth_weight,+x.fly_weight]])),ext=new Map(pred.filter(x=>x.forest==="Apennines"&&x.split==="forest"&&+x.cutoff===5&&x.model==="all").map(x=>[x.species,logit(+x.pred_upper)]));
const bm=new Map(bat.filter(x=>x.exact_species==="True").map(x=>[[x.plot,x.layer,x.taxon.toLowerCase().replaceAll(" ","_")].join("|"),+x.passes]));
const plots=[];
for(const [plot,g] of group(env,x=>x.plot)){
 if(g.length!==2)throw Error("bad paired layers");const l=g.find(x=>x.layer==="ground"),h=g.find(x=>x.layer==="canopy");if(!l||!h||+l.n_traps!==1||+h.n_traps!==1)throw Error("effort");
 const block=[l.Mean_tree_height_m,l.Mean_basal_area_m2_ha,l.Mean_DBH_cm].join("|");if(block!==[h.Mean_tree_height_m,h.Mean_basal_area_m2_ha,h.Mean_DBH_cm].join("|"))throw Error("block");
 const prey=["moths","flies"].map(k=>Math.log((+h[k]+.5)/(+l[k]+.5))),open=+h.open_sky_pct- +l.open_sky_pct;
 const spp=species.map(s=>{let a=bm.get([plot,"ground",s].join("|")),b=bm.get([plot,"canopy",s].join("|"));if(a===undefined||b===undefined)throw Error("missing species");let w=W.get(s);return{s,l:a,h:b,n:a+b,eta:ext.get(s),food:(w[0]*prey[0]+w[1]*prey[1])/(w[0]+w[1])}});
 plots.push({plot,block,prey,open,spp});
}
const orig=plots.filter(p=>p.spp.filter(s=>s.n>0).length>=2);
function old(beta){return mean(orig,p=>{let g=p.spp.filter(s=>s.n>0),v=[];for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){let a=g[i],b=g[j],o=(a.h+.5)/(a.n+1)-(b.h+.5)/(b.n+1),q=sigmoid(a.eta+beta*a.food)-sigmoid(b.eta+beta*b.food);v.push(Math.abs(o-q))}return mean(v)})}
const replay=[0,.5].map(beta=>{let v=old(beta),e=+reported.find(x=>+x.cutoff===5&&+x.beta===.5&&x.scenario===(beta===0?"frozen":"plot_prey")).gap_mae;if(Math.abs(v-e)>1e-8)throw Error("prior replay");return{beta,observed:v,published:e,error:v-e}});
const lf=[0];for(let i=1;i<=2000;i++)lf[i]=lf[i-1]+Math.log(i);const lc=(n,k)=>lf[n]-lf[k]-lf[n-k];
function tab(p,cut){const spp=p.spp.filter(s=>s.n>=cut),N=sum(spp,s=>s.n),H=sum(spp,s=>s.h);if(spp.length<2||H===0||H===N)return null;let states=[];function rec(i,remaining,k,log){if(i===spp.length-1){if(remaining>=0&&remaining<=spp[i].n)states.push({k:[...k,remaining],log:log+lc(spp[i].n,remaining)});return}for(let j=Math.max(0,remaining-sum(spp.slice(i+1),s=>s.n));j<=Math.min(spp[i].n,remaining);j++)rec(i+1,remaining-j,[...k,j],log+lc(spp[i].n,j))}rec(0,H,[],0);return {...p,spp,N,H,states,obs:spp.map(s=>s.h),logobs:sum(spp,s=>lc(s.n,s.h))}}
const dot=(a,b)=>sum(a,(x)=>0)+a.reduce((s,x,i)=>s+x*b[i],0);
function calc(t,eta,x=null){let max=-Infinity;for(const s of t.states)max=Math.max(max,s.log+dot(s.k,eta));let z=0,a=0,b=0;for(const s of t.states){let w=Math.exp(s.log+dot(s.k,eta)-max);z+=w;if(x){let q=dot(s.k,x);a+=w*q;b+=w*q*q}}let loss=max+Math.log(z)-t.logobs-dot(t.obs,eta);return {loss,g:x?a/z-dot(t.obs,x):0,h:x?Math.max(0,b/z-(a/z)**2):0}}
const defs={external:{local:false},external_food:{local:false,fixed:.5},static:{local:true},fixed_food:{local:true,fixed:.5},food:{local:true,food:true},structure:{local:true,veg:true},both:{local:true,food:true,veg:true}};
function fit(train,model,groupKey){
const d=defs[model],byG=group(train,t=>t[groupKey]),m=mean(train,t=>t.open),sd=Math.sqrt(mean(train,t=>(t.open-m)**2))||1;
const D=train.map(t=>({...t,eta:t.spp.map(s=>s.eta+(d.fixed||0)*s.food),w:100/(byG.get(t[groupKey]).length*t.N),z:(t.open-m)/sd}));
const coords=[];if(d.local)for(const sp of species)coords.push({kind:"species",sp,v:0,pen:1});
if(d.food)coords.push({kind:"food",v:0,pen:2});
if(d.veg)for(const sp of species)coords.push({kind:"veg",sp,v:0,pen:4});
function feat(c,t,z){return t.spp.map(s=>c.kind==="food"?s.food:c.kind==="species"?(s.s===c.sp?1:0):(s.s===c.sp?z:0))}
for(const c of coords)c.x=D.map(t=>feat(c,t,t.z));
function grad(c){let g=c.pen*c.v,h=c.pen;for(let i=0;i<D.length;i++){let t=D[i],v=calc(t,t.eta,c.x[i]);g+=t.w*v.g;h+=t.w*v.h}return[g,h]}
function obj(c,step){let v=.5*c.pen*(c.v+step)**2;for(let i=0;i<D.length;i++){let t=D[i];v+=t.w*calc(t,t.eta.map((q,j)=>q+step*c.x[i][j])).loss}return v}
let it=0,maxg=0;for(;coords.length&&it<2000;it++){for(const c of coords){let [g,h]=grad(c);if(Math.abs(g)<1e-9)continue;let step=Math.max(-2,Math.min(2,-g/h)),old=obj(c,0);for(let j=0;j<30;j++){if(obj(c,step)<=old+1e-10){c.v+=step;for(let i=0;i<D.length;i++)D[i].eta=D[i].eta.map((q,j)=>q+step*c.x[i][j]);break}step*=.5}}maxg=Math.max(...coords.map(c=>Math.abs(grad(c)[0])));if(maxg<1e-7)break}if(maxg>1e-5)throw Error("fit "+model+" "+maxg);
const coef=coords.map(({x,...c})=>c);return{it,maxg,coef,predict:t=>t.spp.map((s,i)=>s.eta+(d.fixed||0)*s.food+sum(coords,c=>c.v*feat(c,t,(t.open-m)/sd)[i]))}}
function evaluate(cut,groupKey){let T=plots.map(p=>tab(p,cut)).filter(Boolean),blocks=group(T,t=>t[groupKey]),rows=[],fits=[];
if(blocks.size<3)return{cut,groupKey,plots:T.length,blocks:blocks.size,stop:true};
for(const [key,te] of blocks){const tr=T.filter(t=>t[groupKey]!==key);for(const model of Object.keys(defs)){let f=fit(tr,model,groupKey);fits.push({key,model,train:tr.length,coef:f.coef,it:f.it,maxg:f.maxg});for(const t of te){let eta=f.predict(t),a=calc(t,eta),pair=[];for(let i=0;i<t.spp.length;i++)for(let j=i+1;j<t.spp.length;j++){let x=t.spp[i],y=t.spp[j],o=Math.log((x.h+.5)/(x.l+.5))-Math.log((y.h+.5)/(y.l+.5)),p=eta[i]-eta[j];pair.push((o-p)**2)}rows.push({key,plot:t.plot,model,n:t.N,species:t.spp.map(s=>s.s),nll:a.loss/t.N,logodds_sq:mean(pair)})}}}
const summary=Object.keys(defs).map(model=>{let g=rows.filter(x=>x.model===model),by=group(g,x=>x.key),baseline=group(rows.filter(x=>x.model==="static"),x=>x.key);return{model,loss:mean([...by.values()],g=>mean(g,x=>x.nll)),logodds_sq:mean([...by.values()],g=>mean(g,x=>x.logodds_sq)),better_static:[...by].filter(([k,g])=>mean(g,x=>x.nll)<mean(baseline.get(k),x=>x.nll)-1e-10).length,full_coef:fit(T,model,groupKey).coef}});
return{cut,groupKey,plots:T.length,blocks:blocks.size,records:sum(T,t=>t.N),summary,fits,rows};
}
const toy=tab({spp:[{n:3,h:1},{n:2,h:1}]},1),z=calc(toy,[0,0]),expected=lc(5,2)-lc(3,1)-lc(2,1);if(Math.abs(z.loss-expected)>1e-10)throw Error("normalization");let e=1e-5,v=calc(toy,[.2,-.1],[1,0]);if(Math.abs((calc(toy,[.2+e,-.1]).loss-calc(toy,[.2-e,-.1]).loss)/(2*e)-v.g)>1e-8)throw Error("gradient");
return {species,raw:{insect:sum(env,x=>+x.Total_individuals),passes:sum(bat,x=>+x.passes),plots:plots.length,blocks:new Set(plots.map(x=>x.block)).size},replay,checks:{normalization:true,gradient:true},results:[evaluate(1,"block"),evaluate(3,"block"),evaluate(5,"block"),evaluate(1,"plot")]};
}
console.log(JSON.stringify(run(data),null,2));
