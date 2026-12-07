// Run at repository root: node prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/capture_plot_check.mjs
import fs from 'node:fs';
import crypto from 'node:crypto';
const paths=["prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/new_forests/caparu_table3_checked.csv","prospective/batter_vertical_db/reversal_v4/madre_selva_2012.csv","prospective/el_vertical_niche_turnover/same_strategy_forest/reported_strategy.csv","prospective/batter_vertical_db/reversal_v4/results/forest_rank_inputs.csv"], blobs=["648961b7037abd33b3d9b9aac2a672a1d3936c98","b39696f21b0bd48de5746eef1e78e7da4ef8932f","c318e7d4c4c4c35285f993d8025943d253427739","060c777d41d29513e6c17a541d49eeda6afedb6c"];
const csvs=paths.map((p,i)=>{const b=fs.readFileSync(p);const sha=crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex');if(sha!==blobs[i])throw Error('input hash mismatch '+p);return b.toString('utf8')});
function analyze(csvs){
const parse=s=>{let [h,...ls]=s.trim().split(/\r?\n/),k=h.split(",");return ls.map(l=>Object.fromEntries(l.split(",").map((v,i)=>[k[i],v])))};
const [cap,ms,strat,rank]=csvs.map(parse);const strategy=new Map(strat.filter(x=>x.split_source==="False").map(x=>[x.species,[x.foraging_stratum,x.dphy_plant,x.dphy_vertebrate,x.dphy_invertebrate].join("|")]));const names={artibeus_anderseni:"dermanura_anderseni",artibeus_cinereus:"dermanura_cinerea",artibeus_gnomus:"dermanura_gnoma",lonchophylla_thomasi:"hsunycteris_thomasi",diaemus_youngui:"diaemus_youngi",mimon_crenulatum:"gardnerycteris_crenulatum"};let observations=[];const push=(source,block,sp,l,h,eff)=>observations.push({source,block,sp,l,h,n:l+h,e:eff,group:strategy.get(sp)||null});
for(const x of cap)for(const z of ["colina","terraza","igapo"])push("Caparu",z,x.species,+x[z+"_low"],+x[z+"_high"],1);
for(const x of ms){let sp=x.source_species.toLowerCase().replaceAll(" ","_");sp=names[sp]||sp;push("Madre_Selva_2012",x.habitat,sp,+x.low,+x.high,1.5)}
const group=(a,key)=>{let m=new Map();for(const x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};const sum=(a,f)=>a.reduce((s,x)=>s+f(x),0);let lf=[0];for(let n=1;n<=10000;n++)lf[n]=lf[n-1]+Math.log(n);
const choose=(n,k)=>k<0||k>n?-Infinity:lf[n]-lf[k]-lf[n-k];
function margins(a,b){let N=a.n+b.n,K=a.h+b.h,d=a.n,min=Math.max(0,d-(N-K)),max=Math.min(d,K);let w=[];for(let k=min;k<=max;k++)w.push({k,lw:choose(K,k)+choose(N-K,d-k)});return {w,obs:a.h}}
function tails(m){let mx=Math.max(...m.w.map(x=>x.lw)),W=sum(m.w,x=>Math.exp(x.lw-mx));return {up:sum(m.w.filter(x=>x.k>=m.obs),x=>Math.exp(x.lw-mx))/W,down:sum(m.w.filter(x=>x.k<=m.obs),x=>Math.exp(x.lw-mx))/W}}
function exactHomogeneity(m1,m2){const total=m1.obs+m2.obs,other=new Map(m2.w.map(x=>[x.k,x.lw])),v=m1.w.filter(x=>other.has(total-x.k)).map(x=>({k:x.k,lw:x.lw+other.get(total-x.k)})),o=v.find(x=>x.k===m1.obs),mx=Math.max(...v.map(x=>x.lw)),W=sum(v,x=>Math.exp(x.lw-mx));return sum(v.filter(x=>x.lw<=o.lw+1e-10),x=>Math.exp(x.lw-mx))/W}
const delta=(a,b)=>100*((a.h+.5)/(a.h+.5+(a.l+.5)*a.e)-(b.h+.5)/(b.h+.5+(b.l+.5)*b.e));
const out=[];for(const cut of [3,5,10])for(const [source,src] of group(observations,x=>x.source)){
 const blocks=group(src,x=>x.block),blockPairs=new Map();for(const [block,g] of blocks)for(const [strategy,ss] of group(g.filter(x=>x.n>=cut&&x.group),x=>x.group)){ss.sort((a,b)=>a.sp.localeCompare(b.sp));for(let i=0;i<ss.length;i++)for(let j=i+1;j<ss.length;j++){let a=ss[i],b=ss[j],key=[a.sp,b.sp].join("|");if(!blockPairs.has(key))blockPairs.set(key,[]);blockPairs.get(key).push({block,a,b,delta:delta(a,b),m:margins(a,b)})}}
 const pairs=[];for(const [key,v] of blockPairs){if(v.length<2)continue;for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++){let a=v[i],b=v[j],t1=tails(a.m),t2=tails(b.m);let rev=(a.delta>0&&b.delta<0)||(a.delta<0&&b.delta>0);let strict=rev&&Math.abs(a.delta)>5&&Math.abs(b.delta)>5;
 pairs.push({key,blocks:[a.block,b.block],counts:[[a.a.h,a.a.l,a.b.h,a.b.l],[b.a.h,b.a.l,b.b.h,b.b.l]],delta:[a.delta,b.delta],rev,strict,p_interaction:exactHomogeneity(a.m,b.m),p_reversal:Math.min(1,2*Math.max(Math.min(t1.up,t2.up),Math.min(t1.down,t2.down)))})}}
 const sorted=[...pairs].sort((a,b)=>a.p_interaction-b.p_interaction);let old=0;for(let i=0;i<sorted.length;i++){old=Math.max(old,Math.min(1,sorted[i].p_interaction*(sorted.length-i)));sorted[i].p_holm=old}
 out.push({source,cut,comparisons:pairs.length,pairs:new Set(pairs.map(x=>x.key)).size,reversals:pairs.filter(x=>x.rev).length,strong:pairs.filter(x=>x.strict).length,interactions_holm:pairs.filter(x=>x.p_holm<.05).length,results:sorted})
}
const totals=[...group(observations,x=>x.source+"|"+x.block)].map(([key,g])=>({key,l:sum(g,x=>x.l),h:sum(g,x=>x.h),matched:sum(g.filter(x=>x.group),x=>x.n)}));
return {totals,out};
}
console.log(JSON.stringify(analyze(csvs),null,2));
