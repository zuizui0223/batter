// Reproduce B13 conditional community capture-rate coordinate comparison.
const fs=require('node:fs');
function analyze(data){
const mean=a=>a.reduce((s,x)=>s+x,0)/a.length,uniq=a=>[...new Set(a)].sort(),q=(a,p)=>{let x=[...a].sort((a,b)=>a-b),i=(x.length-1)*p,j=Math.floor(i);return x[j]+(x[Math.min(j+1,x.length-1)]-x[j])*(i-j)},group=(a,key)=>{let m=new Map;for(const x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
function random(seed){let x=seed>>>0;return()=>{x^=x<<13;x^=x>>>17;x^=x<<5;return(x>>>0)/4294967296}}
function run(panels,coord="mid",hFactors={}){
 const groups=group(panels,p=>p.study),studies=[...groups.keys()].sort(),n=studies.length;if(n<2)return {studies:n,stop:"<2 studies"};
 let rows=[];
 for(let [s,pp] of groups){for(let p of pp){
   let z=p.strata.map(r=>r[coord]),y=p.strata.map(r=>Math.log(r.rate)),x=z.map(v=>(v-mean(z))/10),xr=z.map(v=>(v-mean(z))/(p.canopy*(hFactors[s]??1))),yc=y.map(v=>v-mean(y));
   for(let i=0;i<z.length;i++)rows.push({study:s,link:p.link,region:p.region,canopy:p.canopy,h:z[i],rate:p.strata[i].rate,x:x[i],xr:xr[i],y:yc[i],w:1/pp.length/z.length,stratum:i});
 }}
 const out=[],folds=[];
 for(let study of studies){
   const tr=rows.filter(r=>r.study!==study),te=rows.filter(r=>r.study===study);if(n-1<1)throw Error("training");
   let aa=0,rr=0,ar=0,ay=0,ry=0;
   for(let r of tr){aa+=r.w*r.x*r.x;rr+=r.w*r.xr*r.xr;ar+=r.w*r.x*r.xr;ay+=r.w*r.x*r.y;ry+=r.w*r.xr*r.y}
   if(!(aa>0&&rr>0))throw Error("singular design");
   const a=ay/aa,b=ry/rr,det=aa*rr-ar*ar,combined=det>1e-12*aa*rr?[(ay*rr-ry*ar)/det,(ry*aa-ay*ar)/det]:null;
   const preds=te.map(r=>({...r,N:0,A:a*r.x,R:b*r.xr,H:combined?combined[0]*r.x+combined[1]*r.xr:null}));out.push(...preds);
   const scores={};for(let m of ["N","A","R","H"])scores[m]=preds.every(r=>r[m]!==null)?preds.reduce((s,r)=>s+r.w*(r.y-r[m])**2,0):null;
   folds.push({study,region:te[0].region,train_studies:n-1,panels:groups.get(study).length,strata:te.length,beta_A:a,beta_R:b,beta_H:combined,...scores,gain_R: scores.A-scores.R});
 }
 const scores={};for(let k of ["N","A","R","H"])scores[k]=folds.every(r=>r[k]!==null)?mean(folds.map(r=>r[k])):null;
 return{studies:n,panels:panels.length,strata:rows.length,regions:uniq(rows.map(r=>r.region)),scores,gain_R:scores.A-scores.R,positive_R:folds.filter(r=>r.gain_R>1e-12).length,positive_A:folds.filter(r=>r.gain_R< -1e-12).length,folds,predictions:out};
}
const primary=run(data.panels);
const variants={lower:run(data.panels,"lo"),upper:run(data.panels,"hi"),nonpoint:run(data.panels.filter(p=>p.strata.every(r=>r.hi>r.lo))),exclude_development:run(data.panels.filter(p=>!["Bernard_2001","Ingle_1993"].includes(p.study)))};
const short=r=>{const {folds,predictions,...rest}=r;return rest};
const gains=primary.folds.map(r=>r.gain_R),rng=random(20261204),bootstrap=Array.from({length:1999},()=>mean(Array.from({length:gains.length},()=>gains[Math.floor(rng()*gains.length)]))),ci=[q(bootstrap,.025),q(bootstrap,.975)];
const rnd=random(20261204),studies=primary.folds.map(r=>r.study);
const pert=Array.from({length:499},()=>{const h=Object.fromEntries(studies.map(s=>[s,Math.exp(Math.log(.8)+rnd()*(Math.log(1.2)-Math.log(.8)))]));return run(data.panels,"mid",h).gain_R});
const omit=Object.fromEntries(primary.folds.map(r=>[r.study,mean(primary.folds.filter(z=>z.study!==r.study).map(z=>z.gain_R))]));
// Independent pair-based direct WLS on centered differences, and fold-loss replay.
let checks=0,maxerr=0;
for(const fold of primary.folds){let aa=0,rr=0,ay=0,ry=0;const groups=group(data.panels.filter(p=>p.study!==fold.study),p=>p.study);
for(let [s,pp] of groups){for(let p of pp){let n=p.strata.length,w=1/(pp.length*n*n);for(let i=0;i<n;i++)for(let j=0;j<i;j++){let dx=(p.strata[i].mid-p.strata[j].mid)/10,dr=dx*10/p.canopy,dy=Math.log(p.strata[i].rate/p.strata[j].rate);aa+=w*dx*dx;rr+=w*dr*dr;ay+=w*dx*dy;ry+=w*dr*dy}}}
for(let e of [Math.abs(ay/aa-fold.beta_A),Math.abs(ry/rr-fold.beta_R)]){maxerr=Math.max(maxerr,e);checks++}
const pp=data.panels.filter(p=>p.study===fold.study);
for(let m of ["N","A","R"]){let loss=0;for(let p of pp){let n=p.strata.length;for(let i=0;i<n;i++)for(let j=0;j<i;j++){let dz=p.strata[i].mid-p.strata[j].mid,dy=Math.log(p.strata[i].rate/p.strata[j].rate),pred=m==="A"?fold.beta_A*dz/10:m==="R"?fold.beta_R*dz/p.canopy:0;loss+=(dy-pred)**2/(pp.length*n*n)}}maxerr=Math.max(maxerr,Math.abs(loss-fold[m]));checks++}
}
if(maxerr>1e-12)throw Error("audit mismatch "+maxerr);
const support=primary.studies>=10&&primary.regions.length>=2&&primary.folds.every(r=>r.train_studies>=5);
const criterion=sign=>support&&sign*primary.gain_R>=.05&&(sign===1?ci[0]>0:ci[1]<0)&&(sign===1?primary.positive_R:primary.positive_A)>=Math.ceil(2/3*primary.studies)&&Object.values(omit).every(v=>sign*v>0)&&["lower","upper","nonpoint"].every(k=>variants[k].studies>=5&&sign*variants[k].gain_R>0);
return {status:"COMPLETE_CURATED_COMMUNITY_PROXY_NO_SPECIES_CALIBRATION",primary,variants:Object.fromEntries(Object.entries(variants).map(([k,v])=>[k,short(v)])),conditional_bootstrap_95:ci,bootstrap_draws:bootstrap,height_perturbation:{min:Math.min(...pert),max:Math.max(...pert),q025:q(pert,.025),median:q(pert,.5),q975:q(pert,.975),relative_win:pert.filter(x=>x>0).length,n:pert.length,draws:pert},omit_study_gains:omit,support,relative_screen:criterion(1),absolute_screen:criterion(-1),audit:{checks,maxerr},limits:["Curated canopy height provenance not verified at observation sites; possibly imputed or broad study representative.","Study-level community capture rates, not species-level or actual flight-height distribution.","Same prior studies overlap repository; no wholly independent validation.","Effort units may differ among studies; within-panel log centering removes only multiplicative constants, not detection and selection differences.","Leave-out score is conditional on observed mean log rate, not absolute count prediction."]};
}
const input=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));console.log(JSON.stringify(analyze(input),null,2));
