const {execFileSync}=require('child_process'),crypto=require('crypto');
const sources=[{"ref":"2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","blob":"e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_INPUT_20261205.json","blob":"5de1ad8d9c84116a60469168f30d7e85d203c71d"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json","blob":"b55265000636c27c0385b86e3c3805ff57fc660c"},{"ref":"4b0f5dc717b3dc5d8f94064bbdd491a0ef79c51a","path":"prospective/held_forest_configuration_spine/capture_5_predictions.json","blob":"9b2601ac63f4a884a0a06b2b46eabaf0f1e3949d"},{"ref":"4b0f5dc717b3dc5d8f94064bbdd491a0ef79c51a","path":"prospective/held_forest_configuration_spine/capture_10_predictions.json","blob":"4bd3c46c7f82f096edfe60cfcabf5d1fda14ad1c"},{"ref":"4b0f5dc717b3dc5d8f94064bbdd491a0ef79c51a","path":"prospective/held_forest_configuration_spine/acoustic_5_predictions.json","blob":"b2ae0df05e3c32fe060dc5a644aa7d5e93fb9e1b"},{"ref":"4b0f5dc717b3dc5d8f94064bbdd491a0ef79c51a","path":"prospective/held_forest_configuration_spine/acoustic_10_predictions.json","blob":"e125900603c51c64bdac6f2aeace6bc5c78d35f8"}];
const run=function run(src){
const assert=(a,m)=>{if(!a)throw Error(m)},sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,unique=a=>[...new Set(a)],group=(a,k)=>{let m=new Map;for(let x of a){let v=k(x);if(!m.has(v))m.set(v,[]);m.get(v).push(x)}return m},median=a=>{let b=a.slice().sort((x,y)=>x-y),n=b.length;return n%2?b[(n-1)/2]:(b[n/2-1]+b[n/2])/2},sig=x=>1/(1+Math.exp(-x)),key=r=>r.forest+"@"+r.condition,metrics=["digit","pf","tv"],cases=["capture_5","capture_10","acoustic_5","acoustic_10"];
let [h,...lines]=src[0].trim().split(/\r?\n/).map(l=>l.split(",")),raw=lines.map(l=>{assert(l.length===h.length,"CSV shape");let r=Object.fromEntries(h.map((k,i)=>[k,l[i]]));for(let k of ["low","high","effort_ratio","records"])r[k]=r[k]===""?NaN:+r[k];return r});
assert(raw.length===594,"raw support");let j=JSON.parse(src[1]),t=JSON.parse(src[2]),traits=new Map(j.traits.map(r=>[r.species,[t.full.scaled[r.species][3],t.full.scaled[r.species][4],t.full.scaled[r.species][1]]]));
let audit={raw_rows:raw.length,trait_taxa:traits.size,prior_y_checks:0,prior_fd_checks:0,max_prior_error:0,fd_identity_checks:0,max_fd_identity_error:0,donor_exclusions:0,roster_checks:0};
function metric(roster,q){
assert(roster.length===q.length&&q.every(x=>x>0&&x<1),"q");let n=q.length,m=mean(q),X=roster.map(s=>traits.get(s)),out={};
for(let [name,idx] of [["digit",[0,1]],["pf",[2]]]){let V=0,C=0;for(let k of idx){let u=mean(X.map(x=>x[k]));V+=mean(X.map(x=>(x[k]-u)**2));C+=mean(X.map((x,i)=>q[i]*(x[k]-u)))**2}if(V<=1e-12)return null;let val=C/(m*(1-m)*V),pooled=0,within=0;for(let i=0;i<n;i++)for(let k=0;k<n;k++){let dist=sum(idx.map(z=>(X[i][z]-X[k][z])**2));pooled+=dist/n**2;within+=dist/n**2*(q[i]*q[k]/m+(1-q[i])*(1-q[k])/(1-m));}let err=Math.abs(val-(1-within/pooled));audit.fd_identity_checks++;audit.max_fd_identity_error=Math.max(audit.max_fd_identity_error,err);assert(err<1e-9&&val>=-1e-10&&val<=1+1e-10,"FD identity");out[name]=val;}
out.tv=.5*mean(q.map(x=>Math.abs(x/m-(1-x)/(1-m))));return out;
}
const zeros={digit:0,pf:0,tv:0};
function vectors(a,fun=mean){return Object.fromEntries(metrics.map(k=>[k,fun(a.map(x=>x[k]))]))}
function summarize(rows,models){
let byPanel=[...group(rows,x=>x.panel)].map(([panel,rr])=>({panel,forest:rr[0].forest,rosters:rr.length,scores:Object.fromEntries(models.map(m=>[m,Object.fromEntries(metrics.map(k=>[k,{mae:mean(rr.map(r=>Math.abs(r.pred[m][k]-r.obs[k]))),bias:mean(rr.map(r=>r.pred[m][k]-r.obs[k])),pred:mean(rr.map(r=>r.pred[m][k])),obs:mean(rr.map(r=>r.obs[k]))}]))]))}));
let byForest=[...group(byPanel,x=>x.forest)].map(([forest,rr])=>({forest,panels:rr.length,scores:Object.fromEntries(models.map(m=>[m,Object.fromEntries(metrics.map(k=>[k,Object.fromEntries(["mae","bias","pred","obs"].map(z=>[z,mean(rr.map(r=>r.scores[m][k][z]))]))]))]))}));
let scores=Object.fromEntries(models.map(m=>[m,Object.fromEntries(metrics.map(k=>[k,Object.fromEntries(["mae","bias","pred","obs"].map(z=>[z,mean(byForest.map(r=>r.scores[m][k][z]))]))]))]));
let contrasts={};for(let [a,b] of [["M0","M1"],["Fmean","M1"],["Fmed","M1"],["Qmean","M1"],["Fmean","Qmean"]].filter(([a,b])=>models.includes(a)&&models.includes(b))){contrasts[a+"_to_"+b]=Object.fromEntries(metrics.map(k=>{let d=byForest.map(r=>r.scores[a][k].mae-r.scores[b][k].mae),g=mean(d),omit=d.length>1?Math.min(...d.map((_,i)=>mean(d.filter((_,j)=>i!==j)))):null,wins=d.filter(x=>x>1e-10).length;return [k,{gain:g,wins,min_omit:omit,n:d.length,robust:d.length>=5&&g>0&&wins>d.length/2&&omit>0}]}))}
let taxa=unique(rows.flatMap(r=>r.roster)),donors=rows.map(r=>r.donor_forests.length),sizes=rows.map(r=>r.roster.length);return {forests:byForest.length,panels:byPanel.length,rosters:rows.length,taxa:taxa.length,unique_rosters:unique(rows.map(r=>r.roster.join("|"))).length,support:byForest.length>=5&&taxa.length>=10,roster_size:sizes.length?{min:Math.min(...sizes),median:median(sizes),max:Math.max(...sizes)}:null,donor_count:donors.length?{min:Math.min(...donors),median:median(donors),max:Math.max(...donors)}:null,donor_target_overlap:unique(rows.flatMap(r=>r.donor_forests)).filter(x=>byForest.some(r=>r.forest===x)),scores,contrasts,byForest}
}
let results={},ledgers={};
for(let c=0;c<cases.length;c++){
let scenario=cases[c],[method,cut]=scenario.split("_");let valid=raw.filter(r=>r.method===method&&r.records>=+cut&&r.tree_match==="True"&&r.forest!=="PedrasGrandes"&&Number.isInteger(r.high)&&Number.isInteger(r.low)&&r.high>=0&&r.low>=0&&r.high+r.low===r.records&&r.effort_ratio>0).map(r=>{let n=Math.min(r.records,30);return {...r,y:Math.log((n*r.high/r.records+.5)/(n*r.low/r.records+.5)/r.effort_ratio)}});
let grouped=group(valid,key);valid=valid.filter(r=>grouped.get(key(r)).length>=2);
let index=new Map(valid.map(r=>[key(r)+"|"+r.species,r]));
let panels=[...group(valid,key)].map(([panel,rr])=>{assert(unique(rr.map(r=>r.effort_ratio)).length===1,"effort mismatch");let rows=rr.filter(r=>traits.has(r.species)),roster=rows.map(r=>r.species).sort(),q=new Map(rows.map(r=>[r.species,sig(r.y)]));return {panel,forest:rr[0].forest,roster,q,metric:roster.length>=3?metric(roster,roster.map(s=>q.get(s))):null}}).filter(r=>r.metric!==null);
let cold=JSON.parse(src[c+3]).cold_folds,whole=[],matched=[],excluded=[];
for(let f of cold){
let rowmap=new Map(f.targets.map(r=>[r.species,r]));for(let r of f.targets){let x=index.get(f.panel+"|"+r.species);assert(x&&x.low===r.low&&x.high===r.high,"previous target mismatch");let e=Math.abs(x.y-r.y);audit.prior_y_checks++;audit.max_prior_error=Math.max(audit.max_prior_error,e);assert(e<1e-10,"prior y");let n=unique(valid.filter(z=>z.species===r.species&&z.forest!==f.forest).map(z=>z.forest)).length;assert(n===r.donors&&n>=2,"donor support");}
let roster=f.targets.filter(r=>traits.has(r.species)).map(r=>r.species).sort();if(roster.length<3){excluded.push({panel:f.panel,reason:"trait roster <3"});continue;}
let targetObs=r=>metric(r,r.map(s=>sig(rowmap.get(s).y))),targetPred=r=>metric(r,r.map(s=>sig(rowmap.get(s).pred.M1))),obs=targetObs(roster),pred=targetPred(roster);if(!obs||!pred){excluded.push({panel:f.panel,reason:"zero variance"});continue;}
for(let [name,i] of [["digit",0],["pf",1]]){for(let [a,b] of [[obs[name],f.scores.M1.fd_obs[i]],[pred[name],f.scores.M1.fd_pred[i]]]){let err=Math.abs(a-b);audit.prior_fd_checks++;audit.max_prior_error=Math.max(audit.max_prior_error,err);assert(err<1e-9,"prior FD replay")}}
let donors=panels.filter(p=>p.forest!==f.forest);assert(donors.every(p=>p.forest!==f.forest),"forest leak");audit.donor_exclusions+=donors.length;
if(!donors.length)continue;
let by=[...group(donors,p=>p.forest)].map(([forest,rr])=>({forest,metric:vectors(rr.map(r=>r.metric))}));
whole.push({forest:f.forest,panel:f.panel,roster,obs,pred:{M0:zeros,M1:pred,Fmean:vectors(by.map(r=>r.metric)),Fmed:vectors(by.map(r=>r.metric),median)},donor_forests:by.map(r=>r.forest),donor_summary:by});
let rosters=new Map();for(let d of donors){let r=roster.filter(s=>d.q.has(s));if(r.length>=3)rosters.set(r.join("|"),r)}
for(let R of rosters.values()){
let ds=donors.filter(d=>R.every(s=>d.q.has(s))),dg=group(ds,d=>d.forest);if(dg.size<2){excluded.push({panel:f.panel,roster:R,reason:"<2 donor forests"});continue;}
let o=targetObs(R),m1=targetPred(R);if(!o||!m1){excluded.push({panel:f.panel,roster:R,reason:"zero variance"});continue;}
let per=[...dg].map(([forest,rr])=>{let vals=rr.map(d=>{assert(d.forest!==f.forest&&R.every(s=>d.q.has(s)),"same roster and held forest");audit.roster_checks++;return {panel:d.panel,q:R.map(s=>d.q.get(s)),metric:metric(R,R.map(s=>d.q.get(s)))}});return {forest,panels:vals,metric:vectors(vals.map(v=>v.metric)),q:R.map((_,i)=>mean(vals.map(v=>v.q[i])))}});
let q=R.map((_,i)=>mean(per.map(v=>v.q[i]))),qmet=metric(R,q);
matched.push({forest:f.forest,panel:f.panel,roster:R,obs:o,target_q:R.map(s=>sig(rowmap.get(s).y)),m1_q:R.map(s=>sig(rowmap.get(s).pred.M1)),qmean:q,pred:{M0:zeros,M1:m1,Fmean:vectors(per.map(v=>v.metric)),Fmed:vectors(per.map(v=>v.metric),median),Qmean:qmet},donor_forests:per.map(v=>v.forest),donors:per});
}}
let models=["M0","M1","Fmean","Fmed","Qmean"];
results[scenario]={whole:summarize(whole,models.slice(0,4)),matched3:summarize(matched,models),matched5:summarize(matched.filter(r=>r.roster.length>=5),models),excluded_count:excluded.length};
ledgers[scenario]={whole,matched,excluded};
}
return {audit,results,ledgers};
};
const src=sources.map(s=>{const b=execFileSync('git',['show',s.ref+':'+s.path],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s.blob)throw Error('blob mismatch');return b.toString('utf8')});console.log(JSON.stringify({...run(src),sources},null,2));
