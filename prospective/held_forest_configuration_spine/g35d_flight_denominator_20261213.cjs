const compute=function compute(){
 let checks=0,maxError=0;
 const eq=(a,b)=>{const e=Math.abs(a-b);checks++;maxError=Math.max(maxError,e);if(!Number.isFinite(e)||e>1e-10)throw Error("identity "+e)};
 const sum=x=>x.reduce((a,b)=>a+b,0),tv=(a,b)=>sum(a.map((x,i)=>Math.abs(x-b[i])))/2;
 const fvals=[.07,.11,.14,.5,.75,1],q=[.2,.3,.5],rows=[];
 for(const f of fvals){
  const lower=q.map(x=>f*x),upper=lower.map(x=>x+1-f);
  const mins=[Infinity,Infinity,Infinity],maxs=[-Infinity,-Infinity,-Infinity];
  let maxTV=0,minDiff=Infinity,maxDiff=-Infinity,n=0;
  for(let i=0;i<=100;i++)for(let j=0;j<=100-i;j++){
   let p=[i/100,j/100,(100-i-j)/100],r=q.map((v,k)=>f*v+(1-f)*p[k]);n++;
   eq(sum(r),1);eq(tv(r,q),(1-f)*tv(p,q));
   for(let k=0;k<3;k++){if(r[k]<lower[k]-1e-10||r[k]>upper[k]+1e-10)throw Error("bound");checks++;mins[k]=Math.min(mins[k],r[k]);maxs[k]=Math.max(maxs[k],r[k]);}
   maxTV=Math.max(maxTV,tv(r,q));minDiff=Math.min(minDiff,r[2]-r[0]);maxDiff=Math.max(maxDiff,r[2]-r[0]);
  }
  for(let k=0;k<3;k++){eq(mins[k],lower[k]);eq(maxs[k],upper[k]);}
  eq(maxTV,(1-f)*(1-Math.min(...q)));eq(minDiff,f*(q[2]-q[0])-(1-f));eq(maxDiff,f*(q[2]-q[0])+(1-f));
  rows.push({flight_fraction:f,flight_rate_to_recorded_time_rate_multiplier:1/f,two_layer_flight_upper_share:.8,two_layer_total_upper_bounds:[f*.8,f*.8+1-f],three_layer_flight_profile:q,three_layer_total_layer_bounds:lower.map((x,i)=>[x,upper[i]]),max_TV_to_flight_profile:maxTV,upper_minus_lower_sharp_bounds:[minDiff,maxDiff],simplex_grid_points:n});
 }
 const example=[{label:"A",f:.07,T:100,C:3},{label:"B",f:.14,T:100,C:4}].map(x=>({...x,T_flight:x.f*x.T,count_per_flight_min:x.C/(x.f*x.T),count_per_recorded_min:x.C/x.T}));
 for(let x of example)eq(x.count_per_recorded_min,x.f*x.count_per_flight_min);
 return {source:{paper_doi:"10.1016/j.cub.2025.10.023",dataset_doi:"10.17632/f6y5m7skz5.6",published_flight_fraction_summaries:[.07,.11,.14],interpretation:"rounded published summaries used only as scenario inputs; no individual data or height distribution inferred"},scenarios:rows,rank_reversal_example:example,audit:{checks,max_error:maxError}};
};
console.log(JSON.stringify(compute(),null,2));
