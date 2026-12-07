const fs=require('fs'),crypto=require('crypto');
function analyze(inputText,predText,priorText){
const input=JSON.parse(inputText),prior=JSON.parse(priorText),mean=a=>a.length?a.reduce((s,v)=>s+v,0)/a.length:null,gb=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},check=(v,m)=>{if(!v)throw Error(m)},uniq=a=>[...new Set(a)],median=a=>{let s=a.slice().sort((x,y)=>x-y),k=s.length>>1;return s.length%2?s[k]:(s[k-1]+s[k])/2},gen=s=>s.split("_")[0];
const [head,...lines]=predText.trim().split(/\r?\n/).map(l=>l.split(",")),num=["observed","P","W","D","A","J","train_forests","train_species","train_genera","train_pairs"],rows=lines.map((x,i)=>{check(x.length===head.length,"CSV "+i);let r=Object.fromEntries(head.map((k,j)=>[k,num.includes(k)?+x[j]:x[j]]));check(num.every(k=>Number.isFinite(r[k])),"finite");return r});
check(rows.length===7250&&input.traits.length===29&&input.rows.length===94&&input.sites.length===10,"source support");
check(new Set(rows.map(r=>[r.scenario,r.split,r.forest,r.condition,r.a,r.b].join("|"))).size===rows.length,"unique prediction keys");
let T=input.traits.map((r,i)=>({species:r.species,i,vouchers:r.vouchers,z:[Math.log(r.AR),Math.log(r.PF),Math.log(r.LD3/r.FL),Math.log(r.LD5/r.FL),Math.log(r.FL)]}));
let mu=T[0].z.map((_,j)=>mean(T.map(x=>x.z[j]))),sd=mu.map((v,j)=>Math.sqrt(mean(T.map(x=>(x.z[j]-v)**2))));
check(sd.every(x=>x>0)&&T.every(r=>r.z.every(Number.isFinite)),"trait scaling");
for(let t of T){t.raw=t.z;t.z=t.z.map((x,j)=>(x-mu[j])/sd[j]);}
const M=new Map(T.map(x=>[x.species,x])),pk=r=>[r.a,r.b].sort().join("|"),allpairs=rows.filter(r=>r.scenario==="primary"&&r.split==="strict");
check(allpairs.length===550&&M.size===29,"primary support");
let pairMap=new Map;
for(let r of rows){let k=pk(r);if(!pairMap.has(k)){let a=M.get(r.a),b=M.get(r.b);check(a&&b&&a.i!==b.i,"pair");let d=a.z.map((x,j)=>x-b.z[j]),K=input.K_triangle[Math.max(a.i,b.i)][Math.min(a.i,b.i)];pairMap.set(k,{pair:k,coarse:Math.hypot(d[0],d[1])/Math.sqrt(2),bone:Math.hypot(d[2],d[3])/Math.sqrt(2),age:(1-K)*66.52,FLgap:Math.abs(a.raw[4]-b.raw[4]),same_genus:gen(r.a)===gen(r.b)});}}
let prim=uniq(allpairs.map(pk)).map(k=>pairMap.get(k)),coarseCut=median(prim.map(x=>x.coarse)),lo=prim.filter(x=>x.coarse<=coarseCut+1e-12),boneCut=median(lo.map(x=>x.bone));
let obs=new Map(input.rows.map(r=>[r.forest+"|"+r.condition+"|"+r.species,r]));
let responseError=0;
function sg(y,p){return y===0||p===0?.5:Math.sign(y)===Math.sign(p)?1:0}
for(let r of rows){let a=obs.get([r.forest,r.condition,r.a].join("|")),b=obs.get([r.forest,r.condition,r.b].join("|"));check(a&&b&&Math.abs(a.effort_ratio-b.effort_ratio)<1e-10,"observation key");let y=Math.log((a.high+.5)/(a.low+.5))-Math.log((b.high+.5)/(b.low+.5));responseError=Math.max(responseError,Math.abs(y-r.observed));Object.assign(r,pairMap.get(pk(r)));r.coarse_group=r.coarse<=coarseCut+1e-12?"low":"high";r.skeletal_group=r.bone<=boneCut+1e-12?"low":"high";r.gap=Math.abs(r.observed);for(let m of ["P","W","D","A","J"]){r["e"+m]=Math.abs(r[m]-r.observed);r["s"+m]=sg(r.observed,r[m]);}r.DW=r.eW-r.eD;r.JA=r.eA-r.eJ;r.DWsign=r.sD-r.sW;r.JAsign=r.sJ-r.sA;}
check(responseError<1e-10,"response replay "+responseError);
const models=["P","W","D","A","J"],keys=["coarse","bone","age","FLgap","gap",...models.map(x=>"e"+x),...models.map(x=>"s"+x),"DW","JA","DWsign","JAsign"];
function summ(r,order="condition"){if(!r.length)return null;let groups=[...gb(r,x=>order==="condition"?x.condition:x.pair).values()];return Object.fromEntries(keys.map(k=>[k,mean(groups.map(g=>mean(g.map(x=>x[k]))))]));}
function acrossForest(r){let gs=[...gb(r,x=>x.forest).values()].map(g=>summ(g));return Object.fromEntries(keys.map(k=>[k,mean(gs.map(z=>z[k]))]));}
let replay=0,replayChecks=0;
for(let z of prior.results)for(let [split,p] of Object.entries(z.splits)){let q=rows.filter(r=>r.scenario===z.sc.name&&r.split===split);check(q.length===p.n,"archived row count");if(!q.length)continue;let m=acrossForest(q);for(let i=0;i<5;i++){replay=Math.max(replay,Math.abs(m["e"+models[i]]-p.mae[i]),Math.abs(m["s"+models[i]]-p.acc[i]));replayChecks+=2;}}
check(replay<1e-10,"archived score replay "+replay);
function calc(name,scenario,split,restriction="all",order="condition"){
 let q=rows.filter(r=>r.scenario===scenario&&r.split===split&&r.coarse_group==="low"&&(restriction==="all"||(restriction==="same_genus"?r.same_genus:!r.same_genus)));
 let forests=[],excluded=[];
 for(let [f,g] of gb(q,x=>x.forest)){let h=g.filter(x=>x.skeletal_group==="high"),l=g.filter(x=>x.skeletal_group==="low");
 if(!h.length||!l.length){excluded.push({forest:f,high:h.length,low:l.length});continue;}
 let H=summ(h,order),L=summ(l,order),diff=Object.fromEntries(keys.map(k=>[k,H[k]-L[k]]));forests.push({forest:f,high_rows:h.length,low_rows:l.length,high_pairs:uniq(h.map(x=>x.pair)).length,low_pairs:uniq(l.map(x=>x.pair)).length,H,L,diff});
 }
 let kept=new Set(forests.map(x=>x.forest)),x=q.filter(r=>kept.has(r.forest)),h=x.filter(r=>r.skeletal_group==="high"),l=x.filter(r=>r.skeletal_group==="low");
 let H=Object.fromEntries(keys.map(k=>[k,mean(forests.map(z=>z.H[k]))])),L=Object.fromEntries(keys.map(k=>[k,mean(forests.map(z=>z.L[k]))])),diff=Object.fromEntries(keys.map(k=>[k,mean(forests.map(z=>z.diff[k]))]));
 let npH=uniq(h.map(x=>x.pair)).length,npL=uniq(l.map(x=>x.pair)).length;
 let support={forests:forests.length,high_rows:h.length,low_rows:l.length,high_pairs:npH,low_pairs:npL,species:uniq(x.flatMap(r=>[r.a,r.b])).length};
 let direction={gap:forests.filter(x=>x.diff.gap>0).length,DW:forests.filter(x=>x.diff.DW>0).length,JA:forests.filter(x=>x.diff.JA>0).length};
 let loo=forests.map((f,i)=>({forest:f.forest,...Object.fromEntries(["gap","DW","JA"].map(k=>[k,mean(forests.filter((_,j)=>j!==i).map(z=>z.diff[k]))]))}));
 let gate=forests.length>=6&&npH>=10&&npL>=10&&diff.gap>0&&diff.DW>0&&direction.gap>=2*forests.length/3&&direction.DW>=2*forests.length/3&&loo.every(x=>x.gap>0&&x.DW>0)&&diff.JA>0;
 let pairFirst={};for(let [g,rr] of [["H",h],["L",l]]){let p=[...gb(rr,r=>r.pair).values()].map(g=>Object.fromEntries(keys.map(k=>[k,mean(g.map(x=>x[k]))])));pairFirst[g]=Object.fromEntries(keys.map(k=>[k,mean(p.map(x=>x[k]))]));}pairFirst.diff=Object.fromEntries(keys.map(k=>[k,h.length&&l.length?pairFirst.H[k]-pairFirst.L[k]:null]));
 return {name,scenario,split,restriction,order,support,H,L,diff,direction,loo,gate,forests,excluded,pair_first:pairFirst};
}
const arms=[calc("primary","primary","strict"),calc("different_genus","primary","strict","different_genus"),calc("same_genus","primary","strict","same_genus"),calc("count10","count10","strict"),calc("voucher2","voucher2","strict"),calc("forest_only","primary","forest"),calc("pair_within_forest","primary","strict","all","pair")];
let fullSummary={low_coarse_pairs:lo.length,unique_pairs:prim.length,high_skeletal_low_coarse_pairs:lo.filter(x=>x.bone>boneCut+1e-12).length,low_skeletal_low_coarse_pairs:lo.filter(x=>x.bone<=boneCut+1e-12).length,coarse_cut:coarseCut,bone_cut:boneCut,traits_mu:mu,traits_sd:sd};
let examples=arms[0].forests.map(x=>x.forest),ledger=rows.filter(r=>r.scenario==="primary"&&r.split==="strict").map(r=>({forest:r.forest,condition:r.condition,a:r.a,b:r.b,observed:r.observed,coarse:r.coarse,bone:r.bone,age:r.age,FLgap:r.FLgap,same_genus:r.same_genus,coarse_group:r.coarse_group,skeletal_group:r.skeletal_group,W:r.W,D:r.D,A:r.A,J:r.J,DW:r.DW,JA:r.JA,DWsign:r.DWsign,JAsign:r.JAsign,paired_forest:examples.includes(r.forest)}));
return {source:{prediction_rows:rows.length,primary_rows:allpairs.length,primary_taxa:T.length,primary_forests:input.sites.length},classification:fullSummary,audit:{response_replay_error:responseError,archive_score_replay_error:replay,archive_score_checks:replayChecks},arms,ledger};
}
const a=process.argv.slice(2);if(a.length!==4)throw Error('input.json held_predictions.csv prior_result.json out.json');const sha=["5de1ad8d9c84116a60469168f30d7e85d203c71d","122577c4f0f65e45568d033a4d8043d8f64fa980","b55265000636c27c0385b86e3c3805ff57fc660c"];const t=a.slice(0,3).map((p,i)=>{let b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')!==sha[i])throw Error('source hash');return b.toString('utf8')});fs.writeFileSync(a[3],JSON.stringify(analyze(...t),null,2)+'\n',{flag:'wx'});
