// Reproduce: node functional_roster.mjs from any directory; writes JSON to stdout.
import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
const files={"traits":"traits.csv","forest":"niche_complementarity/forest_pairs.csv","repeat":"pair_transfer/predictions.csv","counts":"global_strategy_layers/field_match.csv"},expected={"traits":"4918c802c8eced5472e6e6bf791ee597abd6973f","forest":"48a6bd750ade86fb06e211c4dca60ba8e8f5c85f","repeat":"12fe6bd79513ac8618a52e4267a3f41c89c071f2","counts":"1e51992869f51d50fad44c9f3e2b24d0f07f9e27"};
function analyze(input){
const ck=(x,s)=>{if(!x)throw Error(s)};
function csv(s){let [h,...ls]=s.trim().split(/\r?\n/);h=h.split(",");return ls.map(l=>{ck(!l.includes('"'),"quoted csv");let a=l.split(",");ck(a.length===h.length,"malformed");return Object.fromEntries(h.map((k,i)=>[k,a[i]]))})}
const diet=["det_inv","det_vend","det_vect","det_vfish","det_vunk","det_scav","det_fruit","det_nect","det_seed","det_plantother"],key=(...x)=>x.join("|"),group=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
let t=new Map;for(let r of csv(input.traits)){ck(!t.has(r.species),"duplicate trait");if(r.analysis_mass_g!==""&&Number.isFinite(+r.analysis_mass_g)&&+r.analysis_mass_g>0&&diet.every(k=>r[k]!==""&&Number.isFinite(+r[k])&&+r[k]>=0)&&Math.abs(diet.reduce((s,k)=>s+ +r[k],0)-100)<1e-6)t.set(r.species,{m:Math.log(+r.analysis_mass_g),d:diet.map(k=>+r[k]/100)})}
const f=csv(input.forest),p=csv(input.repeat),cnt=new Map;for(let r of csv(input.counts)){let k=key(r.method,r.forest,r.species);ck(r.low!==""&&r.high!==""&&Number.isFinite(+r.low)&&Number.isFinite(+r.high)&&+r.low>=0&&+r.high>=0,"invalid counts");ck(!cnt.has(k),"duplicate count row");cnt.set(k,+r.low+ +r.high)}
const panels=new Map,obs=new Map;for(let r of f){let k=key(r.method,r.forest),k2=key(k,r.a,r.b);ck(!obs.has(k2),"duplicate forest pair");ck(r.upper_a!==""&&r.upper_b!==""&&[+r.upper_a,+r.upper_b].every(v=>Number.isFinite(v)&&v>=0&&v<=1),"invalid q");obs.set(k2,Math.abs(+r.upper_a- +r.upper_b));if(!panels.has(k))panels.set(k,new Set);panels.get(k).add(r.a);panels.get(k).add(r.b)}
ck([...panels.values()].reduce((s,x)=>s+x.size,0)===159,"BM roster");for(let [k,s] of panels)for(let v of s)ck(cnt.has(key(k,v))&&cnt.get(key(k,v))>=5,"count support "+key(k,v));
ck(p.length===389&&new Set(p.map(r=>key(r.method,r.a,r.b))).size===176,"repeat count");const seen=new Set;for(let r of p){let k=key(r.method,r.forest,r.a,r.b);ck(!seen.has(k),"repeat duplicate");seen.add(k);ck(obs.has(k)&&Math.abs(obs.get(k)-Math.abs(+r.observed))<1e-9,"response mismatch")}
const configs=[{name:"primary",cutoff:5,bw:1,domain:"both"},{name:"half_bandwidth",cutoff:5,bw:.5,domain:"both"},{name:"double_bandwidth",cutoff:5,bw:2,domain:"both"},{name:"mass_only",cutoff:5,bw:1,domain:"mass"},{name:"diet_only",cutoff:5,bw:1,domain:"diet"},{name:"threshold10",cutoff:10,bw:1,domain:"both"}];
function sim(a,b,c){let x=t.get(a),y=t.get(b);let m=Math.exp(-Math.abs(x.m-y.m)/(Math.log(2)*c.bw)),d=x.d.reduce((s,v,i)=>s+Math.min(v,y.d[i]),0);return c.domain==="mass"?m:c.domain==="diet"?d:m*d}
function design(c){
let rosters=new Map,coverage=[];for(let [k,set] of panels){let roster=[...set].filter(s=>cnt.get(key(k,s))>=c.cutoff),known=roster.filter(s=>t.has(s));let admit=known.length>=3&&known.length/roster.length>=.8;coverage.push({panel:k,roster:roster.length,complete:known.length,admit});if(admit)rosters.set(k,known)}
let rows=[];for(let r of p){let k=key(r.method,r.forest),roster=rosters.get(k);if(!roster||!roster.includes(r.a)||!roster.includes(r.b))continue;let other=roster.filter(s=>s!==r.a&&s!==r.b);ck(other.length>0,"empty other");let C=mean(other.map(s=>Math.min(sim(r.a,s,c),sim(r.b,s,c))));rows.push({method:r.method,forest:r.forest,pair:key(r.a,r.b),y:obs.get(key(k,r.a,r.b)),C,R:Math.log(other.length)})}
let gr=group(rows,r=>key(r.method,r.pair));rows=rows.filter(r=>gr.get(key(r.method,r.pair)).length>=2);return {rows,coverage}
}
function contrast(r,donors){ck(donors.length>0,"empty donors");let base=mean(donors.map(x=>x.y));return {...r,base,dy:r.y-base,dxR:r.R-mean(donors.map(x=>x.R)),dxC:r.C-mean(donors.map(x=>x.C))}}
function fit(rows){
let g=group(rows,r=>r.forest),w=rows.map(r=>1/(g.size*g.get(r.forest).length));let avg=fn=>rows.reduce((s,r,i)=>s+w[i]*fn(r),0);
let sr=Math.sqrt(avg(r=>r.dxR**2)),sc=Math.sqrt(avg(r=>r.dxC**2));if(sr<1e-10||sc<1e-10)return {stop:"zero_feature_scale",sr,sc};
let cross=avg(r=>r.dxR/sr*r.dxC/sc),det=1-cross*cross;if(det<1e-8)return {stop:"rank_deficient",sr,sc,det};
let u=avg(r=>r.dxR/sr*r.dy),v=avg(r=>r.dxC/sc*r.dy),lambda=.1,D=(1+lambda)**2-cross**2;
let r0=u/(1+lambda)/sr,br=((1+lambda)*u-cross*v)/D/sr,bc=((1+lambda)*v-cross*u)/D/sc;
// Independently verify normal equations using original scale and weighted residuals.
let er=avg(r=>r.dxR/sr*(r.dy-br*r.dxR-bc*r.dxC))-.1*br*sr,ec=avg(r=>r.dxC/sc*(r.dy-br*r.dxR-bc*r.dxC))-.1*bc*sc;ck(Math.abs(er)<1e-9&&Math.abs(ec)<1e-9,"normal equation");
return {r0,br,bc,sr,sc,cross,det}
}
const clip=x=>Math.max(0,Math.min(1,x));const reports=[];
for(let c of configs){let {rows,coverage}=design(c);let methods=[];for(let method of ["acoustic","capture"]){let a=rows.filter(r=>r.method===method),forests=[...new Set(a.map(r=>r.forest))].sort(),folds=[];
for(let held of forests){let train=a.filter(r=>r.forest!==held),test=a.filter(r=>r.forest===held);let gr=group(train,r=>r.pair),trainRows=train.filter(r=>gr.get(r.pair).length>=2).map(r=>contrast(r,gr.get(r.pair).filter(x=>x.forest!==r.forest))),testRows=test.filter(r=>gr.has(r.pair)).map(r=>contrast(r,gr.get(r.pair)));let nForests=new Set(trainRows.map(x=>x.forest)).size,nPairs=new Set(trainRows.map(x=>x.pair)).size;
ck(trainRows.every(r=>r.forest!==held)&&testRows.length===test.length,"held-out leakage/support");
if(nForests<3||nPairs<10){folds.push({forest:held,stop:"insufficient_training_support",nForests,nPairs,nTest:testRows.length});continue}
let fitr=fit(trainRows);if(fitr.stop){folds.push({forest:held,...fitr,nForests,nPairs,nTest:testRows.length});continue}
let scored=testRows.map(r=>({pair:r.pair,observed:r.y,N:r.base,R:clip(r.base+fitr.r0*r.dxR),F:clip(r.base+fitr.br*r.dxR+fitr.bc*r.dxC),dxR:r.dxR,dxC:r.dxC}));let score={};for(let m of ["N","R","F"])score[m]=100*mean(scored.map(r=>Math.abs(r[m]-r.observed)));folds.push({forest:held,nForests,nPairs,nTrain:trainRows.length,nTest:testRows.length,fit:fitr,mae_pp:score,gain_R_F:score.R-score.F,gain_N_F:score.N-score.F,scored})
}
let eligible=folds.filter(x=>!x.stop),full=forests.length>0&&eligible.length===forests.length;
let result={method,rows:a.length,pairs:new Set(a.map(r=>r.pair)).size,forests:forests.length,eligible_folds:eligible.length,full,folds};
if(full){let N=mean(eligible.map(r=>r.mae_pp.N)),R=mean(eligible.map(r=>r.mae_pp.R)),F=mean(eligible.map(r=>r.mae_pp.F));Object.assign(result,{N,R,F,gain_R_F:R-F,gain_N_F:N-F,positive_folds:eligible.filter(r=>r.gain_R_F>0).length,positive_coefs:eligible.filter(r=>r.fit.bc>0).length})}
methods.push(result)}
reports.push({config:c,coverage,methods})}
let primary=reports[0];ck(primary.methods[0].rows===113&&primary.methods[1].rows===190,"frozen primary support mismatch");
return {status:"EXPLORATORY_ROSTER_FOREST_TRANSFER",source_checks:{bm_roster:159,repeated_rows:389,pairs:176,normal_equations:true},reports}
}
const input={};for(const [k,p] of Object.entries(files)){const raw=readFileSync(new URL("../"+p,import.meta.url));if(createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex")!==expected[k])throw Error("source blob mismatch");input[k]=raw.toString("utf8")}
console.log(JSON.stringify({protocol:"5012f732aea36544d1d0a45640128cffe0007664",sourceBlobs:expected,...analyze(input)},null,2));
