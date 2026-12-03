// Execute with node stage_b14_compare.cjs B14_REPEATED_PAIR_INPUT.json
const fs=require('node:fs');
function run(input){
const mean=a=>a.length?a.reduce((s,v)=>s+v,0)/a.length:null;
const group=(a,key)=>{let m=new Map;for(let x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
const uniq=a=>[...new Set(a)].sort();const q=(a,p)=>{if(!a.length)return null;let b=[...a].sort((x,y)=>x-y),i=(b.length-1)*p,j=Math.floor(i);return b[j]+(b[Math.min(j+1,b.length-1)]-b[j])*(i-j)};
const exact=r=>/^[a-z]+_[a-z]+$/.test(r.species)&&r.source_species.toLowerCase().trim().replace(/\s+/g,"_")===r.species;
function rand(seed){let x=seed>>>0;return()=>{x^=x<<13;x^=x>>>17;x^=x<<5;return(x>>>0)/4294967296}}
function make(o={}){
 const panels=input.panels.filter(p=>!(o.omit??[]).includes(p.study));
 const cand=[],counts=[];const cut=o.cut??5,c=o.pseudocount??.5,coord=o.coord??"mid",historic=new Set(["sturnira_lilium","artibeus_jamaicensis","platyrrhinus_helleri"]);
 for(let p of panels){
  let rows=p.rows.filter(r=>exact(r)&&r.low+r.high>=cut&&(!o.history||!historic.has(r.species))&&(!o.raw||(r.low>0&&r.high>0))).sort((a,b)=>a.species.localeCompare(b.species));
  let gap=coord==="lo"?p.u0-p.l0:coord==="hi"?p.u1-p.l1:(p.u0+p.u1-p.l0-p.l1)/2,H=p.H*(o.Hf?.[p.study]??1);
  if(!(gap>0&&H>0))throw Error("height");
  for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){
   let a=rows[i],b=rows[j],pc=o.raw?0:c,d=Math.log((a.high+pc)/(a.low+pc))-Math.log((b.high+pc)/(b.low+pc));
   if(!Number.isFinite(d))throw Error("response");
   cand.push({pair:a.species+"|"+b.species,a:a.species,b:b.species,study:p.study,forest:p.forest,continent:p.study==="Ingle"?"Asia":"Americas",gap,H,d,xA:gap/15,xR:gap/H*25/15,counts:[a.low,a.high,b.low,b.high]});
  }
  counts.push({study:p.study,eligible_species:rows.length,eligible_pairs:rows.length*(rows.length-1)/2});
 }
 let pairs=group(cand,r=>r.pair),multiplicity={};
 for(let [k,v] of pairs)multiplicity[v.length]=(multiplicity[v.length]??0)+1;
 let recurrent=[...pairs.entries()].filter(([k,v])=>new Set(v.map(r=>r.study)).size>=3);
 const predicted=[];
 for(let [pair,rr] of recurrent){
  for(let r of rr){
   let tr=rr.filter(t=>t.study!==r.study);
   if(tr.length<2)throw Error("leak/support");
   let sum=k=>tr.reduce((s,t)=>s+k(t),0),n=tr.length;
   let bN=mean(tr.map(t=>t.d)),bA=sum(t=>t.xA*t.d)/sum(t=>t.xA*t.xA),bR=sum(t=>t.xR*t.d)/sum(t=>t.xR*t.xR);
   let z=t=>t.xR-t.xA,aa=sum(t=>t.xA**2)/n+.1,bb=sum(t=>z(t)**2)/n+.1,ab=sum(t=>t.xA*z(t))/n,ay=sum(t=>t.xA*t.d)/n,by=sum(t=>z(t)*t.d)/n,det=aa*bb-ab*ab;
   let m1=(ay*bb-by*ab)/det,m2=(by*aa-ay*ab)/det;
   predicted.push({...r,train_studies:tr.map(t=>t.study),N:bN,A:bA*r.xA,R:bR*r.xR,M:m1*r.xA+m2*z(r),coefficients:{N:bN,A:bA,R:bR,M:[m1,m2]}});
  }
 }
 const models=["N","A","R","M"],sign=(x)=>Math.abs(x)<=1e-12?0:Math.sign(x);
 let folds=[...group(predicted,r=>r.study)].sort(([a],[b])=>a.localeCompare(b)).map(([study,rr])=>{
  let scores={};for(let m of models){scores[m]={mse:mean(rr.map(r=>(r[m]-r.d)**2)),mae:mean(rr.map(r=>Math.abs(r[m]-r.d))),concordance:mean(rr.filter(r=>sign(r.d)!==0).map(r=>sign(r[m])===0?.5:sign(r[m])===sign(r.d)?1:0))}}
  return {study,pairs:rr.length,scores,gain_R_A:scores.A.mse-scores.R.mse,gain_R_N:scores.N.mse-scores.R.mse,gain_A_N:scores.N.mse-scores.A.mse};
 });
 const scores=Object.fromEntries(models.map(m=>[m,Object.fromEntries(["mse","mae","concordance"].map(k=>[k,mean(folds.map(f=>f.scores[m][k]).filter(x=>x!==null))]))]));
 let species=uniq(predicted.flatMap(r=>[r.a,r.b])),genera=uniq(species.map(s=>s.split("_")[0])),continents=uniq(predicted.map(r=>r.continent));
 return {source_panels:counts,all_pair_instances:cand.length,unique_pairs:pairs.size,multiplicity,eligible_studies:folds.length,recurrent_pairs:recurrent.length,species,genera,continents,eligible_instances:predicted.length,scores,folds,predicted};
}
const primary=make(),variants={lower:make({coord:"lo"}),upper:make({coord:"hi"}),count10:make({cut:10}),raw:make({raw:true}),pc025:make({pseudocount:.25}),pc1:make({pseudocount:1}),history:make({history:true}),provenance:make({omit:["Bernard","Ingle","Gregorin"]})};
const rng=rand(20261204),bootstrap={},omit={};
for(let key of ["gain_R_A","gain_R_N","gain_A_N"]){let vals=primary.folds.map(r=>r[key]);let draws=Array.from({length:1999},()=>vals.length?mean(Array.from({length:vals.length},()=>vals[Math.floor(rng()*vals.length)])):null).filter(v=>v!==null);bootstrap[key]={mean:mean(vals),interval:[q(draws,.025),q(draws,.975)],positive:vals.filter(v=>v>1e-12).length,negative:vals.filter(v=>v< -1e-12).length};omit[key]=Object.fromEntries(primary.folds.map(r=>[r.study,mean(primary.folds.filter(v=>v.study!==r.study).map(v=>v[key]))]));}
const rnd=rand(20261204),pert=[];
for(let i=0;i<499;i++){let Hf=Object.fromEntries(input.panels.map(p=>[p.study,Math.exp(Math.log(.8)+rnd()*(Math.log(1.2)-Math.log(.8)))])),r=make({Hf});if(r.eligible_studies>0)pert.push({R_A:r.scores.A.mse-r.scores.R.mse,R_N:r.scores.N.mse-r.scores.R.mse});}
const ps=key=>{let v=pert.map(x=>x[key]);return{n:v.length,min:v.length?Math.min(...v):null,max:v.length?Math.max(...v):null,median:q(v,.5),positive:v.filter(x=>x>0).length,interval:[q(v,.025),q(v,.975)]}};
let checks=0,maxerr=0;function check(e){if(!Number.isFinite(e)||e>1e-10)throw Error("independent audit "+e);checks++;maxerr=Math.max(maxerr,e)}
// Independent direct log-rate contrast and closed-form one-parameter fit replay on actual held rows.
let by=group(primary.predicted,r=>r.pair);
for(let r of primary.predicted){
 let tr=by.get(r.pair).filter(t=>t.study!==r.study),direct=t=>Math.log((t.counts[1]+.5)*(t.counts[2]+.5)/((t.counts[0]+.5)*(t.counts[3]+.5)));
 check(Math.abs(direct(r)-r.d));
 check(Math.abs(mean(tr.map(direct))-r.N));
 for(let m of ["A","R"]){let x=t=>m==="A"?t.gap/15:t.gap*25/(15*t.H),den=tr.reduce((s,t)=>s+x(t)**2,0),b=tr.reduce((s,t)=>s+x(t)*direct(t),0)/den;check(Math.abs(b*x(r)-r[m]))}
}
let geometry_checks=0,geometry_max=0;
for(let p of input.panels)for(let b of [-.2,-.05,0,.05,.2]){
 const avg=(a,c,shift)=>{if(a===c||b===0)return Math.exp(b*(a-shift));return (Math.exp(b*(c-shift))-Math.exp(b*(a-shift)))/(b*(c-a))};
 let ground=Math.log(avg(p.u0,p.u1,0)/avg(p.l0,p.l1,0)),clearance=Math.log(avg(p.u0,p.u1,p.H)/avg(p.l0,p.l1,p.H));let err=Math.abs(ground-clearance);if(err>1e-10)throw Error("geometry identity");geometry_checks++;geometry_max=Math.max(geometry_max,err);
}
let support=primary.eligible_studies>=8&&primary.species.length>=20&&primary.genera.length>=10&&primary.recurrent_pairs>=10&&primary.continents.length>=2;
function summary(r){let {predicted,...rest}=r;return rest}
return {status:support?"SCORE_COMPLETE_SCREEN_PENDING":"SUPPORT_STOP_EXPLORATORY_SCORE_ONLY",support,primary,variants:Object.fromEntries(Object.entries(variants).map(([k,r])=>[k,summary(r)])),bootstrap,omit_study:omit,canopy_perturbation:{R_A:ps("R_A"),R_N:ps("R_N")},audit:{checks,maxerr,geometry_checks,geometry_max},limitations:["Nominal study canopy heights, not verified local net point heights.","Repeated pair comparisons are not independent biological replicates.","No species-specific true height or detection calibration; no atlas update.","No promotion if support fails."]};
}
console.log(JSON.stringify(run(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2));
