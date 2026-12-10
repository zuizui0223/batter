// node vp10.cjs VP10_INPUT.json > VP10_RESULT.json
function run(I){
 const sum=a=>a.reduce((s,x)=>s+x,0),avg=a=>a.length?sum(a)/a.length:null,sg=x=>Math.abs(x)<1e-10?0:Math.sign(x),tol=1e-9;let checks=0,maxerror=0;
 const ok=(v,m)=>{checks++;if(!v)throw Error(m)},near=(x,y,m)=>{let e=Math.abs(x-y);maxerror=Math.max(maxerror,e);ok(Number.isFinite(e)&&e<tol,m+" "+e)};
 const slopes=I.playback.slopes,angle=I.playback.angle;
 function b(f,h){ok(f>=20-1e-10&&f<=50+1e-10,"interpolation domain");let j=slopes.findIndex(x=>x.f>=f);if(j<0)j=slopes.length-1;if(slopes[j].f===f)return slopes[j][h];let a=slopes[j-1],z=slopes[j];return a[h]+(z[h]-a[h])*(f-a.f)/(z.f-a.f)}
 function penalty(f,h,a){return (angle[h][0]+angle[h][1]*f)*a}
 function logR(f,h,L,a){let B=b(f,h),P=penalty(f,h,a),d=(L+I.playback.intercept-P)/B;ok(d>=0,"no below-1m extrapolation");near(I.playback.intercept-B*d-P,-L,"threshold equation");return d}
 function logE(f,g,L,k,u,l){return k*(logR(f,g[0],L,u)-logR(f,g[1],L,l))}
 function bounds(f,g,L,k){let lo=logE(f,g,L,k,180,0),hi=logE(f,g,L,k,0,180);ok(lo<=hi,"individual range");return [lo,hi]}
 function pairRows(rows){let out=[];for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){let a=rows[i],b=rows[j];out.push({a:a.species,b:b.species,i,j,delta:a.y-b.y,lowPF:sg(b.PF-a.PF)})}return out}
 function count(p,deltas){let v={n:p.length,correct:0,wrong:0,ties:0,traitTies:0,reversed:0,originalTies:0};p.forEach((r,i)=>{let s=sg(deltas[i]);if(!r.lowPF)v.traitTies++;else if(!s)v.ties++;else if(s===r.lowPF)v.correct++;else v.wrong++;if(sg(r.delta)*s===-1)v.reversed++;if(!sg(r.delta))v.originalTies++});ok(v.n===v.correct+v.wrong+v.ties+v.traitTies,"pair accounting");return {...v,concordance:(v.correct+.5*v.ties)/(v.n-v.traitTies)||0}}
 function classify(p,range){let out={correct:0,wrong:0,unresolved:0,traitTies:0,observedSignGuaranteed:0};for(let i=0;i<p.length;i++){let r=p[i],[lo,hi]=range[i],s=lo>1e-10?1:hi< -1e-10?-1:0;if(!r.lowPF)out.traitTies++;else if(!s)out.unresolved++;else if(s===r.lowPF)out.correct++;else out.wrong++;if(s&&s===sg(r.delta))out.observedSignGuaranteed++}ok(p.length===out.correct+out.wrong+out.unresolved+out.traitTies,"bound accounting");return out}
 const geometry={open_forest:["open","forest"],forest_forest:["forest","forest"],open_open:["open","open"],forest_open:["forest","open"]};
 const angles=[0,45,90,135,180],Ls=[30,40,50],ks=[1,2,3],hvals=[.5,.25,1],minF=[20,30];
 let cohorts={},arms=[];
 for(let [panel,rr] of [["Germany",I.germany],["Guiana",I.guiana]])for(let fmin of minF)for(let h of hvals){
  let rows=rr.filter(r=>r.PF>=fmin&&r.PF<=50).map(r=>({...r,y:Math.log((r.upper+h)/(r.lower+h))}));for(let r of rows){ok(r.upper>=0&&r.lower>=0&&r.upper+r.lower>0,"count support");near(Math.exp(r.y),(r.upper+h)/(r.lower+h),"odds")}
  let pairs=pairRows(rows);cohorts[`${panel}_${fmin}_${h}`]={n:rows.length,excluded:rr.filter(r=>r.PF<fmin||r.PF>50).map(r=>({species:r.species,PF:r.PF})),rows,pairs,observed:count(pairs,pairs.map(x=>x.delta))};
  for(let [gn,g] of Object.entries(geometry))for(let L of Ls)for(let k of ks){
   let scenarios=[],ranges=pairs.map(()=>[Infinity,-Infinity]),diffRanges=pairs.map(()=>[Infinity,-Infinity]);let ind=rows.map(r=>bounds(r.PF,g,L,k));
   for(let u of angles)for(let l of angles){
    let ell=rows.map(r=>logE(r.PF,g,L,k,u,l)),res=rows.map((r,i)=>r.y-ell[i]),d=pairs.map(r=>res[r.i]-res[r.j]);
    d.forEach((v,i)=>{ranges[i][0]=Math.min(ranges[i][0],v);ranges[i][1]=Math.max(ranges[i][1],v);let p=pairs[i],e=ell[p.i]-ell[p.j];diffRanges[i][0]=Math.min(diffRanges[i][0],e);diffRanges[i][1]=Math.max(diffRanges[i][1],e);near(v,p.delta-e,"contrast identity");ok(ell[p.i]>=ind[p.i][0]-tol&&ell[p.i]<=ind[p.i][1]+tol,"angle enclosure")});
    scenarios.push({u,l,ell,res,stats:count(pairs,d),maxDifferentialExposure:Math.exp(Math.max(...ell)-Math.min(...ell))});
   }
   // A linear function of shared angles attains extrema at grid corners, so all angles in [0,180] covered.
   let indRanges=pairs.map(p=>[p.delta-ind[p.i][1]+ind[p.j][0],p.delta-ind[p.i][0]+ind[p.j][1]]);
   ranges.forEach((r,i)=>{ok(r[0]>=indRanges[i][0]-tol&&r[1]<=indRanges[i][1]+tol,"shared interval within independent");near(r[0],pairs[i].delta-diffRanges[i][1],"shared lower");near(r[1],pairs[i].delta-diffRanges[i][0],"shared upper")});
   let front=scenarios.find(x=>x.u===0&&x.l===0);
   arms.push({panel,fmin,h,geometry:gn,L,k,n:rows.length,front,scenarios,shared:{range:ranges,stats:classify(pairs,ranges),minConcordance:Math.min(...scenarios.map(x=>x.stats.concordance)),maxConcordance:Math.max(...scenarios.map(x=>x.stats.concordance))},independent:{speciesBounds:ind,range:indRanges,stats:classify(pairs,indRanges)}});
  }
 }
 let trophic=[],tr=I.trophic.species,obs=Math.log(tr[0].ratio/tr[1].ratio);
 let moth=I.trophic.prey[0],dip=I.trophic.prey[1],preyContrast=(moth.upper/moth.lower)/(dip.upper/dip.lower);
 for(let [gn,g] of Object.entries(geometry))for(let L of Ls)for(let k of ks){
  let cases=[];for(let u of angles)for(let l of angles){let d=logE(tr[0].PF,g,L,k,u,l)-logE(tr[1].PF,g,L,k,u,l);cases.push({u,l,differential:Math.exp(d),residual:Math.exp(obs-d)})}
  let A=bounds(tr[0].PF,g,L,k),B=bounds(tr[1].PF,g,L,k),ind=[Math.exp(A[0]-B[1]),Math.exp(A[1]-B[0])],indResidual=[Math.exp(obs)/ind[1],Math.exp(obs)/ind[0]];
  let shared=[Math.min(...cases.map(x=>x.differential)),Math.max(...cases.map(x=>x.differential))],sharedResidual=[Math.min(...cases.map(x=>x.residual)),Math.max(...cases.map(x=>x.residual))];
  near(sharedResidual[0],Math.exp(obs)/shared[1],"trophic shared lower");near(sharedResidual[1],Math.exp(obs)/shared[0],"trophic shared upper");ok(shared[0]>=ind[0]-tol&&shared[1]<=ind[1]+tol,"trophic bounds");
  trophic.push({geometry:gn,L,k,front:cases.find(x=>x.u===0&&x.l===0),shared,sharedResidual,independent:ind,independentResidual:indResidual,cases});
 }
 const curve=[20,25,30,35,40,45,50].map(f=>{let open=Math.exp(logR(f,"open",40,0)),forest=Math.exp(logR(f,"forest",40,0));return {f,open,forest,ratio:open/forest,areaRatio:(open/forest)**2,volumeRatio:(open/forest)**3}});
 return {version:"VP10",checks,maxerror,cohorts,curve,arms,trophic:{observedBatContrast:Math.exp(obs),preyContrast,mothRatio:moth.upper/moth.lower,dipRatio:dip.upper/dip.lower,scenarios:trophic}};
}
if(require.main===module){const fs=require('node:fs');console.log(JSON.stringify(run(JSON.parse(fs.readFileSync(process.argv[2],'utf8')))))}module.exports=run;
