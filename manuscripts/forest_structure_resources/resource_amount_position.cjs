const fs=require('fs'),crypto=require('crypto');
const source={"ref":"1036df4be7d002d0be621d4162600398f323bff7","path":"manuscripts/forest_structure_resources/FLOODPLAIN_RESPONSE_MECHANISM_RESULT_20261210.json","blob":"73547cc350c0c9ec0702cd293c68aeeca3d393b2"};
const run=function run(src){
 const R=JSON.parse(src),sum=a=>a.reduce((s,x)=>s+x,0),f=x=>x/(1+x),logit=p=>Math.log(p/(1-p)),sigmoid=x=>1/(1+Math.exp(-x)),audit={checks:0,max_relative_error:0,max_derivative_error:0},assert=(x,m)=>{if(!x)throw Error(m)};
 function ck(a,b,tol=1e-9){let e=Math.abs(a-b)/Math.max(1,Math.abs(a),Math.abs(b));assert(e<tol,"identity "+a+" "+b);audit.checks++;audit.max_relative_error=Math.max(audit.max_relative_error,e)}
 const eff={amana:{n:[4*4*5.5*10*36,4*4*5.5*3*36],f:[3*4*5.5*10*36,3*4*5.5*3*36]},madre:{n:[4*25*24*6,6*25*24*6],f:[4*25*24*6,6*25*24*6]}};
 const cases=[{id:"Amana_varzea",type:"amana",T:R.comparisons.varzea.amana_table,prior:R.comparisons.varzea.modes.find(x=>x.pseudo===0).amana},{id:"Amana_igapo",type:"amana",T:R.comparisons.igapo.amana_table,prior:R.comparisons.igapo.modes.find(x=>x.pseudo===0).amana},{id:"Madre_Selva_flooded",type:"madre",T:R.madre_selva.table,prior:R.comparisons.varzea.modes.find(x=>x.pseudo===0).madre_selva}];
 let result={};
 for(let c of cases){let e=eff[c.type],arms={};
 for(let exposure of [.8,1,1.25]){
  let rows=c.T.map((r,i)=>{assert(r.n.every(x=>x>0)&&r.f.every(x=>x>0),"positive");let a=r.n.map((x,z)=>1000*x/e.n[z]),b=r.f.map((x,z)=>1000*x/(e.f[z]*exposure)),ratios=b.map((v,z)=>v/a[z]),q0=a[1]/sum(a),q1=b[1]/sum(b),totalRatio=sum(b)/sum(a),dlog=logit(q1)-logit(q0);ck(q0,c.prior[i].upper_rate_n);ck(q1,c.prior[i].upper_rate_f);ck(dlog,c.prior[i].delta);ck(ratios[0],totalRatio*(1-q1)/(1-q0));ck(ratios[1],totalRatio*q1/q0);
   let [l,u]=a,[L,U]=b,[ra,rb]=ratios,M=Math.abs(ra-rb)>1e-12?(ra*(l+U)-rb*(u+L))/(ra-rb):null;
   let sharedCeiling={M,feasible:M!==null&&M>Math.max(...a,...b)};if(sharedCeiling.feasible){let scales=[ra*(M-l)/(M-L),rb*(M-u)/(M-U)];ck(scales[0],scales[1]);sharedCeiling.c=scales[0];}
   let qOnly={effective0:[1-q0,q0],effective1:[1-q1,q1],fixed_total:1};ck(sum(qOnly.effective0),1);ck(sum(qOnly.effective1),1);ck(qOnly.effective1[1],q1);
   return{species:r.species,counts_n:r.n,counts_f:r.f,rate_n:a,rate_f:b,rate_ratio:ratios,q0,q1,total_rate_ratio:totalRatio,dlog,linear_total_only_compatible:Math.abs(ra-rb)<1e-10,pure_fixed_effective_total_redistribution_compatible:(ra-1)*(rb-1)<0,shared_species_ceiling:sharedCeiling,q_only_redistribution:qOnly};});
  let rr=rows.flatMap(r=>r.rate_ratio),lo=Math.min(...rr),hi=Math.max(...rr),dir=lo>1?"increase":hi<1?"decrease":"mixed",C=dir==="increase"?2*hi:dir==="decrease"?.5*lo:null;
  if(C!==null)for(let r of rows){r.total_only_witness=r.rate_ratio.map((v,z)=>{let x=(C-v)/(C*(v-1)),K=1/x,M=r.rate_n[z]/f(x);assert(x>0&&M>0&&K>0,"positive witness");ck(M*f(1/K),r.rate_n[z]);ck(M*f(C/K),r.rate_f[z]);return{layer:z===0?"lower":"upper",effective_resource_n:1,effective_resource_f:C,K,M,pred_n:M*f(1/K),pred_f:M*f(C/K)};});}
  let sc=rows.every(r=>r.shared_species_ceiling.feasible)?rows.map(r=>r.shared_species_ceiling.c):null;
  arms[exposure]={rows,min_rate_ratio:lo,max_rate_ratio:hi,total_monotone_direction:dir,minimum_scale_for_increase:dir==="increase"?hi:null,maximum_scale_for_decrease:dir==="decrease"?lo:null,synthetic_shared_scale:C,shared_species_ceiling_scales:sc,exact_shared_scale_and_species_ceiling:sc!==null&&Math.abs(Math.log(sc[0]/sc[1]))<1e-9,nominal_exposure_multiplier:exposure};
 }
 result[c.id]={effort:e,arms};
 }
 let factorial=[];for(let model of ["linear","saturation"])for(let T of [.25,1,4])for(let p of [.2,.5,.8]){let x=[T*(1-p),T*p],g=model==="linear"?v=>v:f,rates=x.map(g),elastic=x.map(v=>model==="linear"?1:1/(1+v)),[a,b]=elastic,J=[[a,-p*a],[b,(1-p)*b]],det=J[0][0]*J[1][1]-J[0][1]*J[1][0];ck(det,a*b);let z=[Math.log(T),logit(p)],evalR=z=>{let t=Math.exp(z[0]),p=sigmoid(z[1]);return [t*(1-p),t*p].map(v=>Math.log(g(v)))};for(let k=0;k<2;k++){let l=z.slice(),u=z.slice();l[k]-=1e-5;u[k]+=1e-5;let L=evalR(l),U=evalR(u);for(let i=0;i<2;i++){let err=Math.abs((U[i]-L[i])/2e-5-J[i][k]);assert(err<1e-8,"derivative");audit.checks++;audit.max_derivative_error=Math.max(audit.max_derivative_error,err);}}factorial.push({model,T,p,rates,total:sum(rates),q:rates[1]/sum(rates),elasticity:elastic,J,det,logit_q_gradient:[b-a,(1-p)*b+p*a]});}
 for(let p of [.2,.5,.8]){let a=factorial.filter(r=>r.model==="linear"&&r.p===p);for(let x of a)ck(x.q,p);}
 return{audit,effort:eff,cases:result,factorial,limits:"All resource witnesses synthetic and outcome-matched, not estimated environmental resource amounts. Capture rates nominal effort-standardized, not feeding rates, actual effort/detection/abundance uncalibrated. Restrictive independent-layer model signatures only."};
};
const b=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==source.blob)throw Error('pin');console.log(JSON.stringify({...run(b.toString('utf8')),source},null,2));
