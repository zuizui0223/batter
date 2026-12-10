const {execFileSync}=require('child_process'),crypto=require('crypto');
const sources=[{"ref":"2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","blob":"e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_INPUT_20261205.json","blob":"5de1ad8d9c84116a60469168f30d7e85d203c71d"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json","blob":"b55265000636c27c0385b86e3c3805ff57fc660c"}];
const run=function run(src){
const assert=(v,m)=>{if(!v)throw Error(m)},sum=a=>a.reduce((x,y)=>x+y,0),avg=a=>a.length?sum(a)/a.length:null,uniq=a=>[...new Set(a)],group=(a,k)=>{let m=new Map;for(let r of a){let v=k(r);if(!m.has(v))m.set(v,[]);m.get(v).push(r)}return m},sig=x=>1/(1+Math.exp(-x)),lex=(a,b)=>a<b?-1:a>b?1:0,pkey=r=>r.forest+"@"+r.condition;
let [header,...lines]=src[0].trim().split(/\r?\n/).map(x=>x.split(","));
let raw=lines.map(x=>{assert(x.length===header.length,"CSV columns");let r=Object.fromEntries(header.map((h,i)=>[h,x[i]]));for(let k of ["low","high","records","effort_ratio"])r[k]=r[k]===""?NaN:+r[k];return r});
assert(raw.length===594,"archive rows");assert(uniq(raw.map(r=>[r.method,pkey(r),r.species].join("|"))).length===raw.length,"duplicate rows");
let j=JSON.parse(src[1]),t=JSON.parse(src[2]),traits=new Map(j.traits.map(r=>[r.species,[t.full.scaled[r.species][3],t.full.scaled[r.species][4],t.full.scaled[r.species][1]]]));
let audit={source_rows:raw.length,trait_species:traits.size,fit_count:0,max_gradient:0,max_iter:0,rank_gap_identity_error:0,anchor_leak_checks:0,fd_range_checks:0};
for(let x of traits.values())assert(x.every(Number.isFinite),"trait finite");
function fit(a){
let sp=group(a,r=>r.species),pan=group(a,pkey),s=new Map([...sp.keys()].map(k=>[k,0])),p=new Map([...pan.keys()].map(k=>[k,0])),b=avg(a.map(r=>r.y));let it=0,g=Infinity;
for(;it<20000;it++){
b=avg(a.map(r=>r.y-s.get(r.species)-p.get(pkey(r))));
for(let [k,v] of sp)s.set(k,sum(v.map(r=>r.y-b-p.get(pkey(r))))/(v.length+1));
for(let [k,v] of pan)p.set(k,sum(v.map(r=>r.y-b-s.get(r.species)))/(v.length+1));
let e=r=>b+s.get(r.species)+p.get(pkey(r))-r.y;
g=Math.max(Math.abs(sum(a.map(e))),...Array.from(sp,([k,v])=>Math.abs(sum(v.map(e))+s.get(k))),...Array.from(pan,([k,v])=>Math.abs(sum(v.map(e))+p.get(k))));
if(g<1e-9)break;
}assert(g<1e-8,"fit convergence");audit.fit_count++;audit.max_gradient=Math.max(audit.max_gradient,g);audit.max_iter=Math.max(audit.max_iter,it+1);return {b,s,p,g};
}
function tv(y){let q=y.map(sig),h=sum(q),l=q.length-h;assert(h>0&&l>0,"layer mass");return .5*sum(q.map(x=>Math.abs(x/h-(1-x)/l)))}
function fd(y,X,dim){let q=y.map(sig),n=y.length,m=avg(q),ind=dim===0?[0,1]:[2],v=0,c=0;for(let k of ind){let u=avg(X.map(x=>x[k]));v+=avg(X.map(x=>(x[k]-u)**2));c+=avg(X.map((x,i)=>q[i]*(x[k]-u)))**2}if(v<=1e-12)return null;let f=c/(m*(1-m)*v);assert(f>=-1e-10&&f<=1+1e-10,"FD range");audit.fd_range_checks++;return f}
function metrics(rs,pred){
let y=rs.map(r=>r.y),d=[],rank=[];for(let i=0;i<rs.length;i++)for(let k=i+1;k<rs.length;k++){let a=y[i]-y[k],b=pred[i]-pred[k];d.push(Math.abs(a-b));rank.push(Math.abs(a)<1e-10||Math.abs(b)<1e-10?.5:+(a*b>0))}
let ce=avg(rs.map((r,i)=>{let z=pred[i]+Math.log(r.effort_ratio);return Math.max(z,0)+Math.log1p(Math.exp(-Math.abs(z)))-r.high/r.records*z}));
let idx=rs.map((r,i)=>traits.has(r.species)?i:-1).filter(i=>i>=0),fdobs=[null,null],fdpred=[null,null];if(idx.length>=3){let X=idx.map(i=>traits.get(rs[i].species));for(let dim of [0,1]){fdobs[dim]=fd(idx.map(i=>y[i]),X,dim);fdpred[dim]=fd(idx.map(i=>pred[i]),X,dim)}}
return {mse:avg(y.map((v,i)=>(v-pred[i])**2)),gap_mae:avg(d),rank:avg(rank),ce,tv_mae:Math.abs(tv(y)-tv(pred)),fd_digit_mae:fdobs[0]===null?null:Math.abs(fdobs[0]-fdpred[0]),fd_pf_mae:fdobs[1]===null?null:Math.abs(fdobs[1]-fdpred[1]),observed_tv:tv(y),pred_tv:tv(pred),fd_obs:fdobs,fd_pred:fdpred,trait_n:idx.length};
}
const keys=["mse","gap_mae","rank","ce","tv_mae","fd_digit_mae","fd_pf_mae"];
function meanObj(vals){let o={};for(let k of keys)o[k]=avg(vals.map(v=>v[k]).filter(Number.isFinite));return o}
function summarize(folds,models){
let panelScores=Array.from(group(folds,r=>r.panel),([panel,rows])=>({panel,forest:rows[0].forest,scores:Object.fromEntries(models.map(m=>[m,meanObj(rows.map(r=>r.scores[m]))]))}));
let byForest=Array.from(group(panelScores,r=>r.forest),([forest,rows])=>({forest,scores:Object.fromEntries(models.map(m=>[m,meanObj(rows.map(r=>r.scores[m]))]))}));
let scores=Object.fromEntries(models.map(m=>[m,meanObj(byForest.map(r=>r.scores[m]))]));
let contrasts={};for(let [a,b] of (models.length===2?[["M0","M1"]]:[["M0","M1"],["M1","M2"],["M0a","M2"],["M2","M3"]])){let o={};for(let k of keys){let diff=byForest.map(r=>({forest:r.forest,a:r.scores[a][k],b:r.scores[b][k]})).filter(r=>Number.isFinite(r.a)&&Number.isFinite(r.b)).map(r=>({forest:r.forest,d:(k==="rank"?-1:1)*(r.a-r.b)}));let g=avg(diff.map(r=>r.d)),loo=diff.length>1?Math.min(...diff.map((_,i)=>avg(diff.filter((x,j)=>i!==j).map(x=>x.d)))):null;o[k]={n:diff.length,gain:g,wins:diff.filter(r=>r.d>1e-10).length,min_omit:loo,robust:diff.length>=5&&g>0&&diff.filter(r=>r.d>1e-10).length>diff.length/2&&loo>0}}contrasts[a+"_to_"+b]=o}
let taxa=uniq(folds.flatMap(r=>r.targets.map(x=>x.species))),uniqueRows=uniq(folds.flatMap(r=>r.targets.map(x=>r.panel+"|"+x.species)));
return {forests:byForest.length,panels:panelScores.length,folds:folds.length,taxa:taxa.length,rows:uniqueRows.length,broad_support:byForest.length>=5&&taxa.length>=20,scores,contrasts,byForest};
}
let scenarios={};
for(let method of ["capture","acoustic"])for(let cutoff of [5,10]){
let a=raw.filter(r=>r.method===method&&r.records>=cutoff&&r.tree_match==="True"&&r.forest!=="PedrasGrandes"&&Number.isInteger(r.high)&&Number.isInteger(r.low)&&r.high>=0&&r.low>=0&&r.high+r.low===r.records&&r.effort_ratio>0).map(r=>{let n=Math.min(30,r.records);return {...r,y:Math.log((n*r.high/r.records+.5)/(n*r.low/r.records+.5)/r.effort_ratio)}});
let gp=group(a,pkey);a=a.filter(r=>gp.get(pkey(r)).length>=2);for(let g of group(a,pkey).values())assert(uniq(g.map(r=>r.effort_ratio)).length===1,"shared effort");
let cold=[],anch=[],excluded=[];
for(let [forest,test] of group(a,r=>r.forest)){
let train=a.filter(r=>r.forest!==forest),model=fit(train),donors=group(train,r=>r.species);
for(let [panel,rows] of group(test,pkey)){
let eligible=rows.filter(r=>uniq((donors.get(r.species)||[]).map(x=>x.forest)).length>=2).sort((a,b)=>lex(a.species,b.species));let x=r=>model.b+model.s.get(r.species);
function evaluate(target,anchors=null,block=null){let preds={M0:target.map(()=>model.b),M1:target.map(x)},cal=null;if(anchors){
assert(!anchors.some(r=>target.some(t=>t.species.split("_")[0]===r.species.split("_")[0])),"anchor leak");audit.anchor_leak_checks+=target.length;
let xb=avg(anchors.map(x)),yb=avg(anchors.map(r=>r.y)),res=yb-xb,den=sum(anchors.map(r=>(x(r)-xb)**2))+anchors.length,d=Math.max(-1,sum(anchors.map(r=>(x(r)-xb)*(r.y-x(r)-res)))/den);
preds.M0a=target.map(()=>yb);preds.M2=target.map(r=>x(r)+res);preds.M3=target.map(r=>x(r)+res+d*(x(r)-xb));cal={xb,yb,res,d,slope:1+d,anchors:anchors.map(r=>({species:r.species,y:r.y,baseline:x(r)}))};
for(let i=0;i<target.length;i++)for(let j=i+1;j<target.length;j++)audit.rank_gap_identity_error=Math.max(audit.rank_gap_identity_error,Math.abs((preds.M1[i]-preds.M1[j])-(preds.M2[i]-preds.M2[j])),Math.abs((1+d)*(preds.M1[i]-preds.M1[j])-(preds.M3[i]-preds.M3[j])));
}
return {forest,panel,block,cal,targets:target.map((r,i)=>({species:r.species,y:r.y,low:r.low,high:r.high,effort:r.effort_ratio,donors:uniq(donors.get(r.species).map(x=>x.forest)).length,pred:Object.fromEntries(Object.entries(preds).map(([m,v])=>[m,v[i]]))})),scores:Object.fromEntries(Object.entries(preds).map(([m,p])=>[m,metrics(target,p)]))};
}
if(eligible.length>=3)cold.push(evaluate(eligible));else excluded.push({panel,reason:"cold<3",eligible:eligible.length});
let blocks=[[],[]];let genus=[...group(eligible,r=>r.species.split("_")[0])].sort((a,b)=>b[1].length-a[1].length||lex(a[0],b[0]));for(let [g,v] of genus)blocks[blocks[0].length<=blocks[1].length?0:1].push(...v);
for(let k=0;k<2;k++)if(blocks[k].length>=2&&blocks[1-k].length>=3)anch.push(evaluate(blocks[k],blocks[1-k],k));else excluded.push({panel,block:k,reason:"anchor<3 or target<2",anchor:blocks[1-k].length,target:blocks[k].length});
}}
scenarios[method+"_"+cutoff]={archive:{rows:a.length,taxa:uniq(a.map(r=>r.species)).length,forests:uniq(a.map(r=>r.forest)).length},cold:summarize(cold,["M0","M1"]),anchor:summarize(anch,["M0","M1","M0a","M2","M3"]),excluded,cold_folds:cold,anchor_folds:anch};
}
assert(scenarios.capture_5.archive.rows===231&&scenarios.acoustic_5.archive.rows===76,"archive eligibility");assert(audit.rank_gap_identity_error<1e-10,"algebra check");return {audit,scenarios};
};
const src=sources.map(s=>{const b=execFileSync('git',['show',s.ref+':'+s.path],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s.blob)throw Error('blob mismatch');return b.toString('utf8')});console.log(JSON.stringify({...run(src),sources},null,2));
