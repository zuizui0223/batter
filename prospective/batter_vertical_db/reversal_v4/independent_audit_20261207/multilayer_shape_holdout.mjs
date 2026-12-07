// Run from repository root: node prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/multilayer_shape_holdout.mjs
import fs from 'node:fs';
import crypto from 'node:crypto';
const paths=["prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/southern_tables.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_captures.csv","prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/bdffp_2020_complete_rows.csv","prospective/el_vertical_niche_turnover/same_strategy_forest/reported_strategy.csv","prospective/el_vertical_niche_turnover/sdm_profile_scale/site_profiles.csv"], blobs=["2bea0e78993fc2fefaf269cb7d14d02663ec6e2f","a95e516c7bb4d636f90badce91aab150e71ffb05","712c32c404136bc0ae97258c4b80d211a9ba9f32","c318e7d4c4c4c35285f993d8025943d253427739","9ab6464b0bbaf9e6b20b734037cec374222500b9"];
const data=paths.map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex')!==blobs[i])throw Error('source mismatch '+p);return b.toString('utf8')});
function analyze(csvs){
const parse=s=>{let [h,...ls]=s.trim().split(/\r?\n/),k=h.split(",");return ls.map(l=>Object.fromEntries(l.split(",").map((v,i)=>[k[i],v])))};
const [south,salto,bd,strats,profile]=csvs.map(parse),S=new Map(strats.filter(x=>x.split_source==="False").map(x=>[x.species,[x.foraging_stratum,x.dphy_plant,x.dphy_vertebrate,x.dphy_invertebrate].join("|")]));
const obs=[],add=(forest,panel,sp,c)=>obs.push({forest,panel,sp,c,n:c.reduce((a,b)=>a+b,0),strategy:S.get(sp)||null});
for(const x of south)add(x.forest,"pooled",x.species,[+x.low,+x.middle,+x.high]);
for(const x of salto)add("SaltoMorato","pooled",x.species,[+x.low,+x.middle,+x.high]);
for(const x of bd){if(!["CF","F"].every(h=>["U","LM","UM","SC"].reduce((s,k)=>s+ +x[h+"_"+k],0)===+x[h+"_total"]))continue;for(const h of ["CF","F"])add("BDFFP",h,x.species,[+x[h+"_U"],+x[h+"_LM"]+ +x[h+"_UM"],+x[h+"_SC"]])}
const sum=(a,f)=>a.reduce((s,x)=>s+f(x),0),avg=(a,f)=>sum(a,f)/a.length,group=(a,key)=>{let m=new Map();for(const x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
const axis=c=>[Math.log((c[2]+.5)/(c[0]+.5)),Math.log(c[1]+.5)-.5*Math.log((c[0]+.5)*(c[2]+.5))];
const diff=(a,b)=>axis(a).map((x,i)=>x-axis(b)[i]);
const lf=[0];for(let i=1;i<=10000;i++)lf[i]=lf[i-1]+Math.log(i);
const choose=(n,k)=>k<0||k>n?-Infinity:lf[n]-lf[k]-lf[n-k];
function conditionalNLL(a,b,ac){const T=a.map((x,i)=>x+b[i]),N=sum(a,x=>x),q=[-ac[0]/2-ac[1]/3,2*ac[1]/3,ac[0]/2-ac[1]/3];let mx=-Infinity,W=0;for(let i=Math.max(0,N-T[1]-T[2]);i<=Math.min(T[0],N);i++)for(let j=Math.max(0,N-i-T[2]);j<=Math.min(T[1],N-i);j++){let k=N-i-j,v=choose(T[0],i)+choose(T[1],j)+choose(T[2],k)+i*q[0]+j*q[1]+k*q[2];if(v>mx){W=W*Math.exp(mx-v)+1;mx=v}else W+=Math.exp(v-mx)}const logObs=sum(a,(x)=>0)+a.reduce((s,x,i)=>s+choose(T[i],x)+x*q[i],0);return (mx+Math.log(W)-logObs)/sum(T,x=>x)}
function predict(cut,clean){let records=obs.filter(x=>x.n>=cut&&x.strategy&&(!clean||x.forest!=="PedrasGrandes")),pairs=[];
for(const [p,g] of group(records,x=>[x.forest,x.panel,x.strategy].join("|"))){g.sort((a,b)=>a.sp.localeCompare(b.sp));for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){let a=g[i],b=g[j];pairs.push({forest:a.forest,panel:a.panel,key:a.sp+"|"+b.sp,a:a.c,b:b.c,axes:diff(a.c,b.c)})}}
let preds=[];for(const [key,g] of group(pairs,x=>x.key)){let forests=group(g,x=>x.forest);if(forests.size<2)continue;for(const [target,rr] of forests){let train=[...forests.entries()].filter(([k])=>k!==target).map(([k,v])=>[k,[avg(v,x=>x.axes[0]),avg(v,x=>x.axes[1])]]),p=[avg(train,x=>x[1][0]),avg(train,x=>x[1][1])];for(const row of rr){let models={null:[0,0],position:[p[0],0],shape:[0,p[1]],both:p};for(const [model,pa] of Object.entries(models)){let ea=(row.axes[0]-pa[0])**2/2,ec=(row.axes[1]-pa[1])**2*2/3;preds.push({...row,training_forests:train.map(x=>x[0]),model,pred:pa,position_sq:ea,shape_sq:ec,clr_sq:ea+ec,nll:conditionalNLL(row.a,row.b,pa),signA:Math.sign(row.axes[0])*Math.sign(pa[0])>0?1:0,signC:Math.sign(row.axes[1])*Math.sign(pa[1])>0?1:0})}}}}
const summary=[];for(const [key,g] of group(preds,x=>[x.forest,x.model].join("|"))){let [forest,model]=key.split("|"),byPair=[...group(g,x=>x.key).values()],metrics={};for(const k of ["position_sq","shape_sq","clr_sq","nll","signA","signC"])metrics[k]=avg(byPair,v=>avg(v,x=>x[k]));summary.push({forest,model,pairs:byPair.length,comparisons:g.length,...metrics})}
const aggregate=[...group(summary,x=>x.model)].map(([model,g])=>({model,forests:g.length,pair_forest:g.reduce((s,x)=>s+x.pairs,0),...Object.fromEntries(["position_sq","shape_sq","clr_sq","nll","signA","signC"].map(k=>[k,avg(g,x=>x[k])]))}));
const envForests=new Set(profile.map(x=>x.forest));const envSupport=preds.filter(x=>x.model==="both"&&envForests.has(x.forest)&&x.training_forests.filter(f=>envForests.has(f)).length>=3).length;
return {cut,clean,observed_species:records.length,eligible_pairs:new Set(preds.map(x=>x.key)).size,eligible_pair_panels:preds.filter(x=>x.model==="both").length,envSupport,summary,aggregate,preds}}
const inventory=[...group(obs,x=>x.forest+"|"+x.panel)].map(([key,g])=>({panel:key,rows:g.length,captures:sum(g,x=>x.n),strategy_matched:g.filter(x=>x.strategy).length}));return{inventory,results:[predict(5,false),predict(10,false),predict(5,true),predict(10,true)]};
}
console.log(JSON.stringify(analyze(data),null,2));
