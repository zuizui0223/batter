// Run at repository root: node prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/shared_forest_shift.mjs
import fs from 'node:fs';
import crypto from 'node:crypto';
const paths=["prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/sdm_forest_inputs.csv","prospective/batter_vertical_db/reversal_v4/results/forest_rank_inputs.csv","prospective/batter_vertical_db/reversal_v4/madre_selva_2012.csv","prospective/batter_vertical_db/reversal_v4/morro_sao_pedro.csv","prospective/el_vertical_niche_turnover/sdm_profile_scale/site_profiles.csv","prospective/el_vertical_niche_turnover/same_strategy_forest/reported_strategy.csv"], blobs=["e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d","b896c98dd12d178db2e20c13fd8c50f629b41c43","060c777d41d29513e6c17a541d49eeda6afedb6c","b39696f21b0bd48de5746eef1e78e7da4ef8932f","5412ca94a5ca1b0729f6876e21715ec46d8a6b8b","9ab6464b0bbaf9e6b20b734037cec374222500b9","c318e7d4c4c4c35285f993d8025943d253427739"];
const data=paths.map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex')!==blobs[i])throw Error('input mismatch '+p);return b.toString('utf8')});
function run(inputs,settings){
const parse=s=>{let [h,...l]=s.trim().split(/\r?\n/),k=h.split(",");return l.map(v=>{let x=v.split(",");if(x.length!==k.length)throw Error("bad width "+v);return Object.fromEntries(x.map((w,i)=>[k[i],w]))})};
const [baseRows,can,ranks,ms,morro,prof,strat]=inputs.map(parse);
const sum=(a,f=x=>x)=>a.reduce((s,x)=>s+f(x),0),mean=(a,f=x=>x)=>sum(a,f)/a.length,group=(a,key)=>{let m=new Map();for(const x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},norm=x=>x.toLowerCase().replaceAll(" ","_");
const rows=baseRows.filter(x=>x.method==="capture"&&x.low!==""&&x.high!==""&&+x.effort_ratio>0).map(x=>({forest:x.forest,campaign:"v3",condition:x.condition,sp:x.species,l:+x.low,h:+x.high,e:+x.effort_ratio}));
for(const x of ms)rows.push({forest:"Madre_Selva",campaign:"Michuy2012",condition:x.habitat,sp:norm(x.source_species),l:+x.low,h:+x.high,e:1.5});
for(const x of morro)rows.push({forest:"MorroSaoPedro",campaign:"Pires2013",condition:"pooled",sp:norm(x.source_species),l:+x.low_captures-+x.low_recaptures,h:+x.high_captures-+x.high_recaptures,e:1});
const key=x=>[x.forest,x.campaign,x.condition,x.sp].join("|"),map=new Map(rows.map(x=>[key(x),x]));if(map.size!==rows.length)throw Error("duplicate");let checks=0;
for(const x of ranks.filter(x=>x.method==="capture"))for(const s of ["a","b"]){let k=key({...x,sp:x[s]}),q=map.get(k);if(!q||q.l!==+x["l"+s]||q.h!==+x["h"+s]||Math.abs(q.e-+x.effort_ratio)>1e-8)throw Error("v4 mismatch "+k);checks++}
const C=new Map(can.map(x=>[x.forest,+x.canopy])),P=new Map(),S=new Map(strat.filter(x=>x.split_source==="False").map(x=>[x.species,[x.foraging_stratum,x.dphy_plant,x.dphy_vertebrate,x.dphy_invertebrate].join("|")]));
for(const [f,g] of group(prof,x=>x.forest)){let z=[...g].sort((a,b)=>+a.lo-+b.lo);if(z.length!==16||z.some((x,i)=>+x.lo!==i*5||+x.hi!==(i+1)*5||!Number.isFinite(+x.p12)||!Number.isFinite(+x.p96)||+x.p12<0||+x.p96<0))throw Error("profile");let p12=z.map(x=>+x.p12),p96=z.map(x=>+x.p96),a=sum(p12),b=sum(p96);if(a<=0||b<=0)throw Error("zero profile");P.set(f,{p12:p12.map(v=>Math.sqrt(v/a)),p96:p96.map(v=>Math.sqrt(v/b)),centroid:p12.reduce((s,v,i)=>s+v*(i*5+2.5),0)/a,canopy:C.get(f)})}
for(const r of rows){r.n=r.l+r.h;r.strategy=S.get(r.sp)||null;if(!Number.isInteger(r.n)||r.h<0||r.l<0||r.e<=0)throw Error("bad count");}
const eligible=rows.filter(x=>P.has(x.forest)&&C.has(x.forest)&&/^[a-z]+_[a-z]+$/.test(x.sp));
const defs={static:[],canopy:["canopy"],centroid12:["centroid"],profile12:["p12"],profile96:["p96"],canopy_profile12:["canopy","p12"],species_profile12:["canopy","p12"]},modelNames=Object.keys(defs);
const sigmoid=x=>x>=0?1/(1+Math.exp(-x)):Math.exp(x)/(1+Math.exp(x)),softplus=x=>Math.max(x,0)+Math.log1p(Math.exp(-Math.abs(x))),loss=(y,eta)=>softplus(eta)-y*eta,dot=(a,b)=>{let v=0;for(let i=0;i<a.length;i++)v+=a[i]*b[i];return v};
const bad=new Set(["BDFFP","PedrasGrandes","Makiling"]),isclean=x=>!bad.has(x.forest)&&!(x.campaign==="Michuy2012"&&x.condition==="floodplain");
function features(train){
 const fs=[...new Set(train.map(x=>x.forest))].sort(),sets={};
 for(const k of ["canopy","centroid","p12","p96"]){const V=fs.map(f=>Array.isArray(P.get(f)[k])?P.get(f)[k]:[P.get(f)[k]]),mu=V[0].map((_,j)=>mean(V,x=>x[j])),scale=Math.sqrt(mean(V,x=>sum(x.map((v,i)=>(v-mu[i])**2))));if(scale<1e-12)throw Error("no variance "+k);sets[k]=new Map([...P.keys()].filter(f=>C.has(f)).map(f=>{let v=P.get(f)[k];if(!Array.isArray(v))v=[v];return[f,v.map((x,i)=>(x-mu[i])/scale)]}));}return sets;
}
function solve(M,b,n){
 let L=M.slice(),x=Float64Array.from(b);
 for(let i=0;i<n;i++){let io=i*n;for(let j=0;j<=i;j++){let v=L[io+j],jo=j*n;for(let k=0;k<j;k++)v-=L[io+k]*L[jo+k];if(i===j){if(v<=0)throw Error("not SPD");L[io+j]=Math.sqrt(v)}else L[io+j]=v/L[jo+j]}}
 for(let i=0;i<n;i++){let v=x[i],io=i*n;for(let j=0;j<i;j++)v-=L[io+j]*x[j];x[i]=v/L[io+i]}
 for(let i=n-1;i>=0;i--){let v=x[i];for(let j=i+1;j<n;j++)v-=L[j*n+i]*x[j];x[i]=v/L[i*n+i]}return x;
}
function fit(train,model,penalty,feat){
 const kinds=defs[model],F=f=>kinds.flatMap(k=>feat[k].get(f)),n=train.length,fx=new Map([...P.keys()].filter(f=>C.has(f)).map(f=>[f,F(f)]));
 const tw=new Map([...group(train,x=>x.forest)].map(([f,g])=>[f,100/sum(g,r=>Math.min(r.n,30))]));
 const y=Float64Array.from(train.map(r=>r.h/r.n)),w=Float64Array.from(train.map(r=>Math.min(r.n,30)*tw.get(r.forest))),offset=Float64Array.from(train.map(r=>Math.log(r.e)));
 function kernel(a,b){let x=fx.get(a.forest),z=fx.get(b.forest),same=a.sp===b.sp,k=100+(same?2:0)+dot(x,z)/(2*penalty);if(same&&model==="species_profile12")for(let j=1;j<x.length;j++)k+=x[j]*z[j]/(8*penalty);return k}
 const K=new Float64Array(n*n);for(let i=0;i<n;i++)for(let j=0;j<=i;j++)K[i*n+j]=K[j*n+i]=kernel(train[i],train[j]);
 function mul(a){let z=new Float64Array(n);for(let i=0;i<n;i++){let v=0,o=i*n;for(let j=0;j<n;j++)v+=K[o+j]*a[j];z[i]=v}return z}
 function objective(a,k){let v=0;for(let i=0;i<n;i++)v+=w[i]*loss(y[i],offset[i]+k[i])+.5*a[i]*k[i];return v}
 let alpha=new Float64Array(n),k=new Float64Array(n),old=objective(alpha,k),it=0,maxg=Infinity;
 for(;it<60;it++){const M=K.slice(),b=new Float64Array(n);for(let i=0;i<n;i++){let p=sigmoid(offset[i]+k[i]),v=Math.max(1e-12,p*(1-p));M[i*n+i]+=1/(w[i]*v);b[i]=k[i]+(y[i]-p)/v}
 let a=solve(M,b,n),step=1,ak=mul(a),o=objective(a,ak);while(o>old+1e-9&&step>1e-7){step*=.5;for(let i=0;i<n;i++)a[i]=alpha[i]+step*(a[i]-alpha[i]);ak=mul(a);o=objective(a,ak)}
 if(o>old+1e-9)throw Error("IRLS objective");alpha=a;k=ak;old=o;maxg=0;for(let i=0;i<n;i++)maxg=Math.max(maxg,Math.abs(alpha[i]-w[i]*(y[i]-sigmoid(offset[i]+k[i]))));if(maxg<1e-7)break;
 }
 if(maxg>2e-5||!Number.isFinite(maxg))throw Error("IRLS "+model+" "+maxg);
 const sp={};for(let i=0;i<n;i++)sp[train[i].sp]=(sp[train[i].sp]||0)+2*alpha[i];
 function pred(r){let eta=0;for(let j=0;j<n;j++)eta+=kernel(r,train[j])*alpha[j];return {eta,p:sigmoid(eta),pobs:sigmoid(eta+Math.log(r.e)),nll:loss(r.h/r.n,eta+Math.log(r.e))}}
 return{pred,sp,it,maxg,objective:old};
}
function score(setting){
 const {cut,clean,mintrain,penalty}=setting,D=eligible.filter(r=>r.n>=cut&&(!clean||isclean(r))),fs=[...new Set(D.map(r=>r.forest))].sort(),predictions=[],folds=[],pairs=[];
 for(const f of fs){let tr0=D.filter(x=>x.forest!==f),rep=new Set([...group(tr0,x=>x.sp)].filter(([k,g])=>new Set(g.map(x=>x.forest)).size>=mintrain).map(([k])=>k)),tr=tr0.filter(x=>rep.has(x.sp)),te=D.filter(x=>x.forest===f&&rep.has(x.sp));if(!te.length||new Set(tr.map(x=>x.forest)).size<3)continue;
 const F=features(tr),models={};
 for(const m of modelNames){const fitm=fit(tr,m,penalty,F);models[m]=fitm;folds.push({forest:f,model:m,train_rows:tr.length,train_species:rep.size,train_forests:new Set(tr.map(x=>x.forest)).size,test_rows:te.length,test_species:new Set(te.map(x=>x.sp)).size,max_gradient:fitm.maxg,iterations:fitm.it,objective:fitm.objective});
 for(const r of te){let p=fitm.pred(r),obs=(r.h+.5)/(r.h+.5+(r.l+.5)*r.e);predictions.push({...r,model:m,obs,...p,mae:Math.abs(p.p-obs)*100})}}
 for(const g of group(te.filter(x=>x.strategy),r=>[r.campaign,r.condition,r.strategy].join("|")).values()){g.sort((a,b)=>a.sp.localeCompare(b.sp));for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){let a=g[i],b=g[j],obsA=(a.h+.5)/(a.h+.5+(a.l+.5)*a.e),obsB=(b.h+.5)/(b.h+.5+(b.l+.5)*b.e),o=(obsA-obsB)*100,logOR=Math.log((a.h+.5)/(a.l+.5)/a.e)-Math.log((b.h+.5)/(b.l+.5)/b.e);
 for(const m of modelNames){let pa=models[m].pred(a),pb=models[m].pred(b),p=(pa.p-pb.p)*100,sgn=Math.abs(o)>5?Math.sign(o)===Math.sign(p)?1:0:null,logORpred=pa.eta-pb.eta;if(m!=="species_profile12"&&Math.abs(logORpred-(models[m].sp[a.sp]-models[m].sp[b.sp]))>1e-9)throw Error("rank invariant");pairs.push({forest:f,campaign:a.campaign,condition:a.condition,key:a.sp+"|"+b.sp,model:m,obs:o,pred:p,mae:Math.abs(o-p),logOR,logORpred,sign:sgn})}}}
 }
 let scores=[];for(const [k,g] of group(predictions,r=>r.forest+"|"+r.model)){let [forest,model]=k.split("|"),sp=group(g,r=>r.sp);scores.push({forest,model,species:sp.size,rows:g.length,n:sum(g,r=>r.n),nll:mean([...sp.values()],v=>mean(v,r=>r.nll)),mae:mean([...sp.values()],v=>mean(v,r=>r.mae))})}
 let pairScores=[];for(const [k,g] of group(pairs,r=>r.forest+"|"+r.model)){let [forest,model]=k.split("|"),p=group(g,r=>r.key),s=[...p.values()].map(v=>v.filter(r=>r.sign!==null)).filter(v=>v.length);pairScores.push({forest,model,pairs:p.size,comparisons:g.length,mae:mean([...p.values()],v=>mean(v,r=>r.mae)),sign:s.length?mean(s,v=>mean(v,r=>r.sign)):null})}
 let agg=modelNames.map(model=>{let g=scores.filter(r=>r.model===model),p=pairScores.filter(r=>r.model===model),sg=p.filter(x=>x.sign!==null);return{model,forests:g.length,nll:mean(g,x=>x.nll),mae:mean(g,x=>x.mae),better_static:g.filter(x=>x.nll<scores.find(y=>y.forest===x.forest&&y.model==="static").nll-1e-12).length,better_canopy:g.filter(x=>x.nll<scores.find(y=>y.forest===x.forest&&y.model==="canopy").nll-1e-12).length,pair_mae:p.length?mean(p,x=>x.mae):null,pair_sign:sg.length?mean(sg,x=>x.sign):null}})
 return{setting,rows:D.length,eligible_species:new Set(D.map(x=>x.sp)).size,held_species:new Set(predictions.map(x=>x.sp)).size,held_rows:predictions.filter(x=>x.model==="static").length,held_pairs:new Set(pairs.map(x=>x.key)).size,aggregate:agg,scores,pairScores,folds,predictions,pairs}
}
return{reconstructed_capture_rows:rows.length,rank_count_checks:checks,eligible_profile_rows:eligible.length,results:settings.map(score)}
}
const settings=[{"cut":5,"clean":false,"mintrain":2,"penalty":1},{"cut":10,"clean":false,"mintrain":2,"penalty":1},{"cut":5,"clean":true,"mintrain":2,"penalty":1},{"cut":10,"clean":true,"mintrain":2,"penalty":1},{"cut":5,"clean":false,"mintrain":1,"penalty":1},{"cut":5,"clean":false,"mintrain":2,"penalty":0.25},{"cut":5,"clean":false,"mintrain":2,"penalty":4}];
console.log(JSON.stringify(run(data,settings),null,2));
