const {execFileSync}=require('child_process'),crypto=require('crypto');
const sources=[{"ref":"8869f08aeb3678d6d4211374e05fa79b73d92bd1","path":"prospective/macro_community_fd/wing_call_transfer/integrated_layer_transfer/amana_annex.csv","blob":"f811a9af40d67e0591230e7d7ec2a07db9a50a94"},{"ref":"196dc9992a2713198b5ca1a3dbf0061f667334a9","path":"manuscripts/forest_structure_resources/MADRE_SELVA_2012_ANNEX6_20261210.json","blob":"1a28e1ac041d6486867d5efdd13ff13da53b65a3"},{"ref":"3174a30eed9d928efbe8b76c129d65875780714c","path":"manuscripts/forest_structure_resources/RESOURCE_AMOUNT_POSITION_RESULT_20261211.json","blob":"fcd750cdf224b97ec27cf495eb449632e0319341"}];
const run=function run(src) {
 const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length,check=(ok,m)=>{if(!ok)throw Error(m)},audit={source:0,fits:0,profile:0,profile_max_rel:0,nesting:0,factorization:0,factorization_max:0,bootstrap_tables:0,exact_states:0,focal_replay:0};
 const [h,...rows]=src[0].trim().split(/\r?\n/).map(s=>s.split(","));check(rows.length===60,"amana rows");
 const A=rows.map(r=>Object.fromEntries(h.map((k,i)=>[k,i===0?r[i]:Number(r[i])]))),M=JSON.parse(src[1]),prev=JSON.parse(src[2]);
 check(M.rows.length===41,"madre rows");
 for(let i=1;i<=4;i++){check(sum(M.rows.map(r=>r[i]))===M.printed_totals[i-1],"source margins");audit.source++;}
 for(let r of A)for(let k of h.slice(1)){check(Number.isInteger(r[k])&&r[k]>=0,"count");audit.source++;}
 const focal=["Artibeus planirostris","Carollia perspicillata"];
 const cases=[["Amana_varzea","varzea"],["Amana_igapo","igapo"],["Madre_Selva_flooded",null]].map(([id,hab])=>{
  let records=hab?A.map(r=>({species:r[h[0]],y:[[r.tf_dry_low,r.tf_dry_high],[r[hab+"_dry_low"],r[hab+"_dry_high"]]]})):M.rows.map(r=>({species:r[0],y:[[r[3],r[4]],[r[1],r[2]]]}));
  // Preserve literal names; reject explicitly unresolved identifications.
  records=records.filter(r=>!/(\bsp\.?|\bspp\.?|\bcf\.?|\baff\.?)(\s|$)/i.test(r.species));
  check(new Set(records.map(r=>r.species)).size===records.length,"duplicate names");
  const e=prev.cases[id].effort;
  for(let z of prev.cases[id].arms["1"].rows){
   let r=records.find(x=>x.species===z.species);check(r&&JSON.stringify(r.y)===JSON.stringify([z.counts_n,z.counts_f]),"focal count replay");audit.focal_replay++;
  }
  return{id,records,e:[e.n.map(x=>x/1000),e.f.map(x=>x/1000)]};
 });
 const flat=x=>x.flat(), xlog=(y,mu)=>y===0?0:mu>0?y*Math.log(mu):-Infinity;
 const ll=(y,mu)=>sum(flat(y).map((v,i)=>xlog(v,flat(mu)[i])-flat(mu)[i]));
 const state=(I,q,e,y)=>{let mu=I.map((t,h)=>[t*(1-q[h])*e[h][0],t*q[h]*e[h][1]]),L=ll(y,mu);let fac=0;
  for(let h=0;h<2;h++){let n=sum(y[h]),t=sum(mu[h]);fac+=xlog(n,t)-t;
   if(n>0){let p=mu[h][1]/t;fac+=xlog(y[h][0],1-p)+xlog(y[h][1],p);}
  }if(Number.isFinite(L)){let err=Math.abs(fac-L);check(err<1e-7,"factorization");audit.factorization++;audit.factorization_max=Math.max(audit.factorization_max,err);}
  return{I,q,mu,ll:L};};
 function optQ(y,e,I){
  if(I===0)return .5;
  let [l,u]=y,[el,eu]=e,D=I*(eu-el),n=l+u,flip=false;
  if(D<0){[l,u]=[u,l];D=-D;flip=true;}
  let q;
  if(n===0)q=D===0?.5:0;
  else if(D===0)q=u/n;
  else if(u===0)q=0;
  else q=2*u/(n+D+Math.sqrt((n-D)**2+4*D*l));
  q=Math.max(0,Math.min(1,q));return flip?1-q:q;
 }
 function fits(y,e,detail=true){
  audit.fits++;let Ns=y.map(sum),N=sum(Ns),U=y[0][1]+y[1][1],ratio=e[0][1]/e[0][0];check(Math.abs(e[1][1]/e[1][0]-ratio)<1e-12,"same ratio required");
  let bR=[0,1].map(z=>(y[0][z]+y[1][z])/(e[0][z]+e[1][z])),bI=sum(bR),bq=bI>0?bR[1]/bI:.5;
  let B=state([bI,bI],[bq,bq],e,y);
  let p=N?U/N:.5,q=p/(ratio+(1-ratio)*p),I=Ns.map((n,h)=>n/(e[h][0]*(1-q)+e[h][1]*q));
  let iFit=state(I,[q,q],e,y);
  let rr=y.map((r,h)=>r.map((v,z)=>v/e[h][z])),fi=rr.map(sum),fq=rr.map((r,h)=>fi[h]?r[1]/fi[h]:.5),IQ=state(fi,fq,e,y);
  let shared=0,qs=[.5,.5];
  if(N>0){let lo=N/sum(e.map(r=>Math.max(...r))),hi=N/sum(e.map(r=>Math.min(...r)));let der=I=>N/I-sum(e.map((r,h)=>r[0]+(r[1]-r[0])*optQ(y[h],r,I)));
   check(der(lo)>-1e-7&&der(hi)<1e-7,"profile bracket");
   for(let j=0;j<65;j++){let mid=(lo+hi)/2;if(der(mid)>0)lo=mid;else hi=mid;}shared=(lo+hi)/2;qs=y.map((r,h)=>optQ(r,e[h],shared));let err=Math.abs(der(shared))/Math.max(1,sum(flat(e)));check(err<1e-10,"profile");audit.profile++;audit.profile_max_rel=Math.max(audit.profile_max_rel,err);
  }
  let Q=state([shared,shared],qs,e,y);
  let ds={B:Math.max(0,2*(IQ.ll-B.ll)),I:Math.max(0,2*(IQ.ll-iFit.ll)),Q:Math.max(0,2*(IQ.ll-Q.ll))};
  check(IQ.ll>=Q.ll-1e-7&&IQ.ll>=iFit.ll-1e-7&&Q.ll>=B.ll-1e-7&&iFit.ll>=B.ll-1e-7,"nested");audit.nesting++;
  if(!detail)return ds;
  let logRatio=fi.every(x=>x>0)?Math.log(fi[1]/fi[0]):null,logit=x=>Math.log(x/(1-x));
  return{B,I:iFit,Q,IQ,deviance:ds,logI:logRatio,deltaQ:fq[1]-fq[0],deltaLogit:fq.every(x=>x>0&&x<1)?logit(fq[1])-logit(fq[0]):null};
 }
 function exactStates(y,e){let n=y.map(sum),u=y[0][1]+y[1][1],N=sum(n),lf=[0];for(let k=1;k<=N;k++)lf[k]=lf[k-1]+Math.log(k);let choose=(a,b)=>lf[a]-lf[b]-lf[a-b],s=[];
  for(let x=Math.max(0,u-n[1]);x<=Math.min(u,n[0]);x++){
   let yy=[[n[0]-x,x],[n[1]-(u-x),u-x]],p=u/N,dev=0;
   for(let a of yy){let t=sum(a);for(let z=0;z<2;z++){let mu=t*(z?p:1-p);if(a[z])dev+=2*a[z]*Math.log(a[z]/mu);}}
   s.push({x,dev:Math.max(0,dev),logw:choose(n[0],x)+choose(n[1],u-x)-choose(N,u)});
  }
  let m=Math.max(...s.map(r=>r.logw)),Z=sum(s.map(r=>Math.exp(r.logw-m)));for(let r of s)r.p=Math.exp(r.logw-m)/Z;check(Math.abs(sum(s.map(r=>r.p))-1)<1e-12,"exact norm");audit.exact_states+=s.length;
  let observed=s.find(r=>r.x===y[0][1]).dev,tail=sum(s.filter(r=>r.dev>=observed-1e-10).map(r=>r.p));return {states:s,observed,tail};
 }
 function rng(s){let x=2166136261;for(let c of s)x=Math.imul(x^c.charCodeAt(0),16777619);x=x>>>0||1;return()=>{x^=x<<13;x^=x>>>17;x^=x<<5;return (x>>>0)/4294967296;};}
 function poisson(mu,u){if(mu===0)return 0;check(mu<500,"Poisson generator range");let L=Math.exp(-mu),k=0,p=1;do{k++;p*=u();}while(p>L);return k-1;}
 function inference(id,rows,e){check(rows.length===2,"focal n");
  let ex=rows.map(r=>exactStates(r.y,e));for(let i=0;i<2;i++)check(Math.abs(ex[i].observed-rows[i].fit.deviance.I)<1e-8,"exact I check");
  let observed=sum(ex.map(r=>r.observed)),tail=0;for(let a of ex[0].states)for(let b of ex[1].states)if(a.dev+b.dev>=observed-1e-10)tail+=a.p*b.p;
  let rep=4999,ran=rng("joint_capture_20261211|"+id),qObs=rows.map(r=>r.fit.deviance.Q),dists=[[],[],[]];
  for(let j=0;j<rep;j++){let dev=rows.map(r=>{let y=r.fit.Q.mu.map(a=>a.map(m=>poisson(m,ran)));audit.bootstrap_tables++;return fits(y,e,false).Q;});dists[0].push(dev[0]);dists[1].push(dev[1]);dists[2].push(sum(dev));}
  let boot=dists.map((d,i)=>{let obs=i===2?sum(qObs):qObs[i],n=d.filter(x=>x>=obs-1e-10).length;let a=d.slice().sort((a,b)=>a-b);return{observed:obs,exceed:n,tail:(n+1)/(rep+1),mean:mean(d),q95:a[Math.floor(.95*(rep-1))]};});
  return{I:{individual:ex.map(({states,...r})=>({...r,states})),observed,tail},Q:{replicates:rep,individual:boot.slice(0,2),joint:boot[2],bootstrap_deviances:dists}};
 }
 // Boundaries include zeros, zero totals and effort ratio < or > one.
 for(let e of [[[20,6],[15,4.5]],[[10,15],[10,15]]])for(let y of [[[0,0],[0,0]],[[0,4],[5,0]],[[4,0],[0,0]],[[0,3],[0,1]],[[4,0],[5,0]],[[1,2],[3,4]]])fits(y,e);
 let results={};
 for(let c of cases){let byExposure={};for(let exposure of [.8,1,1.25]){
  let e=[c.e[0],c.e[1].map(x=>x*exposure)];
  let arms={};for(let arm of ["focal","shared5","shared10"]){
   let raw=arm==="focal"?focal.map(s=>c.records.find(r=>r.species===s)):c.records.filter(r=>r.y.every(a=>sum(a)>=(arm==="shared5"?5:10)));
   check(raw.every(Boolean),"focal missing");
   let ledger=raw.map(r=>({...r,fit:fits(r.y,e)})),n=ledger.length,counts=sum(ledger.map(r=>sum(flat(r.y)))),dev=Object.fromEntries(["B","I","Q"].map(k=>[k,sum(ledger.map(r=>r.fit.deviance[k]))]));
   arms[arm]={n,counts,summary:{dev,dev_per_species:Object.fromEntries(Object.entries(dev).map(([k,v])=>[k,v/n])),dev_per_record:Object.fromEntries(Object.entries(dev).map(([k,v])=>[k,v/counts])),I_increase:ledger.filter(r=>r.fit.logI>0).length,I_decrease:ledger.filter(r=>r.fit.logI<0).length,q_increase:ledger.filter(r=>r.fit.deltaQ>1e-12).length,q_decrease:ledger.filter(r=>r.fit.deltaQ<-1e-12).length,same_direction_layers:ledger.filter(r=>{let [a,b]=r.fit.IQ.mu.map((x,h)=>x.map((v,z)=>v/e[h][z]));return (b[0]-a[0])*(b[1]-a[1])>0}).length,mean_abs_logI:mean(ledger.map(r=>Math.abs(r.fit.logI))),mean_abs_deltaQ:mean(ledger.map(r=>Math.abs(r.fit.deltaQ))),finite_logit:ledger.filter(r=>r.fit.deltaLogit!==null).length},ledger};
   if(arm==="focal"&&exposure===1)arms[arm].inference=inference(c.id,ledger,e);
  }byExposure[exposure]={effort:e,arms};
 }results[c.id]=byExposure;}
 return {audit,results,limitations:"Record-scale independent Poisson; conditional exact allocation and approximate fitted-null intensity bootstrap only. No causal resource effect, true abundance, station-level replication or biological p-value. Outcome-aware focal pair and selected secondary roster. Shared baseline across Amanã contrasts."};
};
const src=sources.map(s=>{const b=execFileSync('git',['show',s.ref+':'+s.path],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s.blob)throw Error('pin');return b.toString('utf8')});console.log(JSON.stringify({...run(src),sources},null,2));
