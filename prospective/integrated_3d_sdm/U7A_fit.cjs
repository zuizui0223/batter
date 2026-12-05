// node prospective/integrated_3d_sdm/U7A_fit.cjs from repo root
const fs=require('fs'),crypto=require('crypto');
const pins={
  "wing": [
    "prospective/macro_community_fd/wing_call_transfer/outputs/macro_foraging_wings/species.csv",
    "5799ff9d0e37a71eeccc932526c839be2c890889"
  ],
  "call": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/traits.csv",
    "4918c802c8eced5472e6e6bf791ee597abd6973f"
  ],
  "jdf": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json",
    "b55265000636c27c0385b86e3c3805ff57fc660c"
  ],
  "south": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/southern_tables.csv",
    "2bea0e78993fc2fefaf269cb7d14d02663ec6e2f"
  ],
  "salto": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_captures.csv",
    "a95e516c7bb4d636f90badce91aab150e71ffb05"
  ],
  "silva": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/silva2020_table1.csv",
    "1cba7712b62498f22224387cc2a187feda1263c4"
  ],
  "san": [
    "prospective/integrated_3d_sdm/U4A_san_rafael_counts.csv",
    "3ca2e6239f9cc21ccb23c3781c12c024090b729c"
  ]
};
const raw={};for(const [k,[p,h]] of Object.entries(pins)){const b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==h)throw Error('pin '+k);raw[k]=b.toString('utf8');}
function run(raw){
const sum=a=>a.reduce((s,v)=>s+v,0),avg=a=>sum(a)/a.length,assert=(c,m)=>{if(!c)throw Error(m)},norm=s=>s.trim().toLowerCase().replace(/\s+/g,"_");
function csv(s){let [h,...r]=s.trim().split(/\r?\n/).map(l=>l.split(","));return r.map(a=>{assert(a.length===h.length,"CSV width");return Object.fromEntries(h.map((k,i)=>[k,a[i]]))})}
function standardized(rows,key,cols){let t=rows.filter(r=>cols.every(k=>+r[k]>0));let m=cols.map(k=>avg(t.map(r=>Math.log(+r[k])))),sd=cols.map((k,j)=>Math.sqrt(avg(t.map(r=>(Math.log(+r[k])-m[j])**2))));assert(sd.every(v=>v>0),"trait sd");let a=new Map();for(const r of t){assert(!a.has(r[key]),"trait duplicate");a.set(r[key],cols.map((k,j)=>(Math.log(+r[k])-m[j])/sd[j]))}return {a,n:t.length,m,sd}}
const wing=standardized(csv(raw.wing),"id",["AR","WL_N_m2"]),acoustic=standardized(csv(raw.call),"species",["PF"]);
const jdf=JSON.parse(raw.jdf).full,skeletal=new Map(Object.entries(jdf.scaled).map(([k,v])=>[k,[v[3],v[4]]]));assert(skeletal.size===29,"skeletal roster");
const domains={wing:wing.a,acoustic:acoustic.a,skeletal};
function rec(s,y){assert(y.every(x=>Number.isInteger(x)&&x>=0),"count");return {s,y,n:sum(y)}}
let panel={Paranapiacaba:csv(raw.south).filter(r=>r.forest==="Paranapiacaba").map(r=>rec(r.species,[+r.low,+r.middle,+r.high])),Salto:csv(raw.salto).map(r=>rec(r.species,[+r.low,+r.middle,+r.high])),SanRafael:csv(raw.san).map(r=>{let v=rec(norm(r.source_label),["A","B","C","D"].map(k=>+r[k]));assert(v.n===+r.table3_total,"San margin");return v})};
let silva=csv(raw.silva),sGood=silva.filter(r=>["cf","f"].every(c=>sum(["u","lm","um","sc"].map(k=>+r[c+"_"+k]))===+r[c+"_total"]));for(const c of ["cf","f"])panel["Silva_"+c]=sGood.map(r=>rec(r.species,["u","lm","um","sc"].map(k=>+r[c+"_"+k])));
assert(sum(panel.Paranapiacaba.map(r=>r.n))===117&&sum(panel.Salto.map(r=>r.n))===1200&&sum(panel.SanRafael.map(r=>r.n))===448,"source totals");
const audit={decomposition:0,rao:0,monotonicity:0,coarse_invariance:0,margin_checks:0,draws:0};
let seed=2166136261;function rng(){seed=(seed+0x6D2B79F5)|0;let t=seed;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296}
function summary(a){let t=a.slice().sort((a,b)=>a-b),q=p=>{let i=(t.length-1)*p,j=Math.floor(i);return t[j]+(t[Math.min(j+1,t.length-1)]-t[j])*(i-j)};return {mean:avg(a),q025:q(.025),q975:q(.975),median:q(.5)}}
const settings=[{id:"primary",cut:5,pc:0,wt:"equal",alt:false,draws:1999},{id:"cut1",cut:1,pc:0,wt:"equal",alt:false,draws:999},{id:"cut10",cut:10,pc:0,wt:"equal",alt:false,draws:999},{id:"pc05",cut:5,pc:.5,wt:"equal",alt:false,draws:999},{id:"count_weights",cut:5,pc:0,wt:"count",alt:false,draws:999},{id:"alt_split",cut:5,pc:0,wt:"equal",alt:true,draws:999}];
function analyze(rows,k,domain,sc){
let x=rows.map(r=>domain.get(r.s)),d=x[0].length,n=rows.length,w=sc.wt==="equal"?rows.map(()=>1/n):rows.map(r=>r.n/sum(rows.map(x=>x.n))),mu=Array.from({length:d},(_,j)=>sum(x.map((v,i)=>v[j]*w[i]))),z=x.map(v=>v.map((a,j)=>a-mu[j])),T=sum(z.map((v,i)=>w[i]*sum(v.map(a=>a*a))));
if(T<=1e-14)return null;
let rao=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)rao+=.5*w[i]*w[j]*sum(x[i].map((v,l)=>(v-x[j][l])**2));audit.rao=Math.max(audit.rao,Math.abs(T-rao));
let split=k===3?(sc.alt?2:1):(sc.alt?1:2),g=[[...Array(split).keys()],[...Array(k-split).keys()].map(i=>i+split)],fine=Array.from({length:k},(_,i)=>[i]);
function fd(Y,groups,check=false){let B=0,W=0,pTotal=0;for(let a of groups){let mass=Y.map((r,i)=>w[i]*(sum(a.map(j=>r[j]))+a.length*sc.pc)/(rows[i].n+k*sc.pc)),p=sum(mass);pTotal+=p;if(!p)continue;let m=Array.from({length:d},(_,j)=>sum(mass.map((v,i)=>v*z[i][j]))/p);B+=p*sum(m.map(a=>a*a));if(check)W+=sum(z.map((v,i)=>mass[i]*sum(v.map((a,j)=>(a-m[j])**2))))}if(check){audit.decomposition=Math.max(audit.decomposition,Math.abs(B+W-T),Math.abs(pTotal-1));}return B/T}
let Y=rows.map(r=>r.y),coarse=fd(Y,g,true),full=fd(Y,fine,true),delta=full-coarse;audit.monotonicity=Math.max(audit.monotonicity,Math.max(0,-delta));assert(delta>=-1e-10,"nested");
function generator(groups){let info=groups.map(a=>{let labels=[],margins=a.map(j=>sum(Y.map(r=>r[j])));for(let i=0;i<n;i++){let ct=sum(a.map(j=>Y[i][j]));for(let j=0;j<ct;j++)labels.push(i)}assert(sum(margins)===labels.length,"margin total");return {a,labels,margins}});return ()=>{let yy=Array.from({length:n},()=>Array(k).fill(0));for(let {a,labels,margins} of info){let lab=labels.slice();for(let j=lab.length-1;j>0;j--){let i=Math.floor(rng()*(j+1));[lab[i],lab[j]]=[lab[j],lab[i]]}let pos=0;for(let k=0;k<a.length;k++){for(let j=0;j<margins[k];j++)yy[lab[pos++]][a[k]]++}for(let i=0;i<n;i++)assert(sum(a.map(j=>yy[i][j]))===sum(a.map(j=>Y[i][j])),"conditional row margin");audit.margin_checks+=n;for(let j=0;j<a.length;j++)assert(sum(yy.map(r=>r[a[j]]))===margins[j],"column margin");audit.margin_checks+=a.length}return yy}}
let all=generator([Array.from({length:k},(_,i)=>i)]),within=generator(g),A=[],B=[];
for(let b=0;b<sc.draws;b++){let a=all(),v=within(),co=fd(v,g),ff=fd(v,fine);audit.coarse_invariance=Math.max(audit.coarse_invariance,Math.abs(co-coarse));audit.monotonicity=Math.max(audit.monotonicity,Math.max(0,co-ff));A.push(fd(a,fine));B.push(ff-co);audit.draws+=2;}
const sa=summary(A),sb=summary(B);return {n,captures:sum(rows.map(r=>r.n)),species:rows.map(r=>r.s),layer_totals:Array.from({length:k},(_,j)=>sum(Y.map(r=>r[j]))),groups:g,T,trait_range:Array.from({length:d},(_,j)=>[Math.min(...x.map(r=>r[j])),Math.max(...x.map(r=>r[j]))]),sparse:n<=3,coarse,full,delta,share:full>1e-15?delta/full:null,full_null:sa,increment_null:sb,full_excess:full-sa.mean,increment_excess:delta-sb.mean,full_above:full>sa.q975,increment_above:delta>sb.q975,null_draws_full:A,null_draws_increment:B}}
let results=[],aggregate=[];
for(let sc of settings){for(let [dn,dm] of Object.entries(domains)){let local=[];for(let [f,rs] of Object.entries(panel)){let eligible=rs.filter(r=>r.n>=sc.cut),rows=eligible.filter(r=>dm.has(r.s));let coverage={eligible:eligible.length,eligible_captures:sum(eligible.map(r=>r.n)),matched:rows.length,matched_captures:sum(rows.map(r=>r.n))};let v=rows.length>=2?analyze(rows,rs[0].y.length,dm,sc):null;if(!v){results.push({setting:sc.id,domain:dn,forest:f,coverage,status:"STOP"});continue}let result={setting:sc.id,domain:dn,forest:f,coverage,...v};local.push(result);results.push(result)}
let prim=local.filter(r=>!r.forest.startsWith("Silva"));if(!prim.length)continue;let A=Array.from({length:sc.draws},(_,i)=>avg(prim.map(r=>r.null_draws_full[i]))),B=Array.from({length:sc.draws},(_,i)=>avg(prim.map(r=>r.null_draws_increment[i])));let v={setting:sc.id,domain:dn,forests:prim.map(r=>r.forest),n_forests:prim.length,coarse:avg(prim.map(r=>r.coarse)),full:avg(prim.map(r=>r.full)),delta:avg(prim.map(r=>r.delta)),full_null:summary(A),increment_null:summary(B),full_positive:prim.filter(r=>r.full_excess>0).length,increment_positive:prim.filter(r=>r.increment_excess>0).length,full_above:prim.filter(r=>r.full_above).length,increment_above:prim.filter(r=>r.increment_above).length};v.full_excess=v.full-v.full_null.mean;v.increment_excess=v.delta-v.increment_null.mean;aggregate.push(v)
}}
assert(audit.decomposition<1e-9&&audit.rao<1e-9&&audit.monotonicity<1e-9&&audit.coarse_invariance<1e-9,"numerical audit");
return {status:"OBSERVED_STRATUM_FD_SCALE_DIAGNOSTIC",settings,trait_reference:{wing:{n:wing.n,mean:wing.m,sd:wing.sd},acoustic:{n:acoustic.n,mean:acoustic.m,sd:acoustic.sd},skeletal:{n:skeletal.size,source:"JDF29 standardized digit ratios"}},source_totals:Object.fromEntries(Object.entries(panel).map(([k,v])=>[k,{n:v.length,captures:sum(v.map(r=>r.n))}])),silva_rejected:silva.filter(r=>!sGood.includes(r)).map(r=>r.species),audit,aggregate,results:results.map(({null_draws_full,null_draws_increment,...r})=>r),notes:"Raw capture allocation only. Equal taxon weights primary. Three nominal-effort campaigns, distinct rosters; unknown-effort Silva kept separate. Null conditional on margins; no ecological p-values. No true height or atlas inference."};
}
console.log(JSON.stringify(run(raw),null,2));
