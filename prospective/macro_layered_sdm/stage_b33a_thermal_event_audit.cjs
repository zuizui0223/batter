function audit(data,res){
 const obs=data.map(x=>({...x,y:x.label==="thermal bat detection"?0:1,x:Math.log(x.duration),night:x.plot+":"+x.date}));
 const sum=a=>a.reduce((x,y)=>x+y,0),avg=a=>sum(a)/a.length,p=z=>1/(1+Math.exp(-z)),root=(f,l,h)=>{if(f(l)>0||f(h)<0)throw Error("unbracketed");for(let j=0;j<100;j++){let m=(l+h)/2;if(f(m)<0)l=m;else h=m;}return (l+h)/2;};
 let count=0,maxerr=0;
 const eq=(a,b,tol=1e-8)=>{let e=Math.abs(a-b);if(!(e<=tol))throw Error("audit mismatch "+a+" "+b);count++;maxerr=Math.max(maxerr,e);};
 function w(a,e){let n={};for(const r of a)n[r.night]=(n[r.night]||0)+1;return a.map(r=>e?1/(Object.keys(n).length*n[r.night]):1/a.length);}
 function cross(a,w,pred){return sum(a.map((r,i)=>-w[i]*Math.log(r.y?pred(r):1-pred(r))));}
 eq(obs.length,res.desc.all.n);eq(sum(obs.map(x=>x.y)),res.desc.all.match);eq(obs.filter(x=>x.individuals>1).length,res.desc.multiple_individual_events);
 for(const d of res.desc.by_duration){const a=obs.filter(x=>(x.duration<=5?"1_<=5":x.duration<=15?"2_>5_to_15":"3_>15")===d.id);eq(a.length,d.n);eq(sum(a.map(x=>x.y)),d.match);}
 for(const s of res.results)for(const [mode,hold] of [["held_plot","plot"],["held_night","night"]]){
  let gains=[];
  const a=s.drop?obs.filter(r=>r.individuals===1):obs;
  for(const f of s[mode].folds){
   let tr=a.filter(r=>r[hold]!==f.id),te=a.filter(r=>r[hold]===f.id),wt=w(tr,s.eq),we=w(te,s.eq);
   const mu=sum(tr.map((r,i)=>r.x*wt[i])),sd=Math.sqrt(sum(tr.map((r,i)=>(r.x-mu)**2*wt[i]))),xs=tr.map(r=>(r.x-mu)/sd),y=sum(tr.map((r,i)=>r.y*wt[i]));
   const intercept=b=>root(c=>sum(tr.map((r,i)=>wt[i]*(p(c+b*xs[i])-r.y))),-50,50);
   const slope=root(b=>{let c=intercept(b);return sum(tr.map((r,i)=>wt[i]*(p(c+b*xs[i])-r.y)*xs[i]))+s.pen*b;},-10,10);
   const b0=intercept(slope);
   eq(mu,f.fit.mu);eq(sd,f.fit.sd);eq(y,f.fit.p0);eq(b0,f.fit.b0);eq(slope,f.fit.b1);
   const n=cross(te,we,r=>y),d=cross(te,we,r=>p(b0+slope*(r.x-mu)/sd));eq(n,f.N);eq(d,f.D);eq(n-d,f.gain);eq(te.length,f.n);gains.push(n-d);
  }
  eq(avg(gains),s[mode].gain);eq(gains.filter(x=>x>0).length,s[mode].positive);
 }
 return {checks:count,max_absolute_discrepancy:maxerr,method:"Nested monotone bisection profile-intercept and slope, independent of Newton Hessian; direct held scores"};
}
console.log(JSON.stringify(audit(require('./B33A_THERMAL_EVENT_INPUT.json').data,require('./STAGE_B33A_THERMAL_EVENT_RESULT.json')),null,2));
