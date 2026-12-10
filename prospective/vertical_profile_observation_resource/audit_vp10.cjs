// node audit_vp10.cjs VP10_INPUT.json VP10_RESULT.json VP10_Germany_LEDGER.json VP10_Guiana_LEDGER.json
function audit(input,result,ledgers){
 const sum=a=>a.reduce((s,x)=>s+x,0),sg=x=>Math.abs(x)<1e-10?0:Math.sign(x);let checks=0,max=0,scenarioCount=0,contrastCount=0;
 const ok=(x,m)=>{checks++;if(!x)throw Error(m)},near=(x,y,m)=>{let e=Math.abs(x-y);max=Math.max(max,e);ok(Number.isFinite(e)&&e<1e-8,m+" "+e)};
 const geometries={open_forest:["open","forest"],forest_forest:["forest","forest"],open_open:["open","open"],forest_open:["forest","open"]};
 // Alternate algebra: interpolate the literal coefficient table and express exposure as radius powers.
 function rad(f,h,L,theta){
  let grid=input.playback.slopes,s=grid.find(x=>x.f===f),j=grid.findIndex(x=>x.f>f),v;
  if(s)v=s[h];else{let a=grid[j-1],b=grid[j],t=(b.f-f)/(b.f-a.f);v=t*a[h]+(1-t)*b[h]}
  let [p,q]=input.playback.angle[h];return Math.pow(Math.E,(L-.58-p*theta-q*f*theta)/v);
 }
 function expRatio(f,g,L,k,a,b){return Math.pow(rad(f,g[0],L,a)/rad(f,g[1],L,b),k)}
 function classify(p,bounds){let correct=0,wrong=0,unresolved=0,ties=0,original=0;
 for(let i=0;i<p.length;i++){let [l,u]=bounds[i],s=l>1e-10?1:u< -1e-10?-1:0;if(s&&s===sg(p[i].delta))original++;if(!p[i].lowPF)ties++;else if(!s)unresolved++;else if(s===p[i].lowPF)correct++;else wrong++}
 return {correct,wrong,unresolved,traitTies:ties,observedSignGuaranteed:original};
 }
 for(let [key,c] of Object.entries(result.cohorts)){let [name,min,h]=key.split("_"),rr=input[name.toLowerCase()].filter(r=>r.PF>=+min&&r.PF<=50);
  near(rr.length,c.n,"cohort n");for(let r of rr){let z=c.rows.find(x=>x.species===r.species);ok(!!z,"source row");near(z.y,Math.log((r.upper+ +h)/(r.lower+ +h)),"source odds")}
  near(c.pairs.length,c.n*(c.n-1)/2,"pair count");
  for(let p of c.pairs){near(p.delta,c.rows[p.i].y-c.rows[p.j].y,"source pair delta");near(p.lowPF,sg(c.rows[p.j].PF-c.rows[p.i].PF),"pair PF")}
 }
 for(let x of result.curve){let a=rad(x.f,"open",40,0),b=rad(x.f,"forest",40,0);near(a,x.open,"curve open");near(b,x.forest,"curve forest");near(a/b,x.ratio,"curve ratio");near((a/b)**2,x.areaRatio,"curve area");near((a/b)**3,x.volumeRatio,"curve volume")}
 for(let ledger of ledgers)for(let arm of ledger.arms){
  let c=result.cohorts[`${arm.panel}_${arm.fmin}_${arm.h}`],p=c.pairs,g=geometries[arm.geometry],L=arm.L,k=arm.k;ok(c.n===arm.n,"arm roster");
  let corners=[0,180],shared=p.map(()=>[Infinity,-Infinity]),inds=[];
  let rlo=c.rows.map(x=>Math.log(expRatio(x.PF,g,L,k,180,0))),rhi=c.rows.map(x=>Math.log(expRatio(x.PF,g,L,k,0,180)));
  for(let i=0;i<c.n;i++){near(rlo[i],arm.independent.speciesBounds[i][0],"species bound low");near(rhi[i],arm.independent.speciesBounds[i][1],"species bound high")}
  for(let x of p)inds.push([x.delta-rhi[x.i]+rlo[x.j],x.delta-rlo[x.i]+rhi[x.j]]);
  for(let u of corners)for(let l of corners){let e=c.rows.map(x=>Math.log(expRatio(x.PF,g,L,k,u,l)));p.forEach((x,i)=>{let d=x.delta-e[x.i]+e[x.j];shared[i][0]=Math.min(shared[i][0],d);shared[i][1]=Math.max(shared[i][1],d)})}
  for(let i=0;i<p.length;i++){for(let j=0;j<2;j++){near(shared[i][j],arm.shared.range[i][j],"shared bound");near(inds[i][j],arm.independent.range[i][j],"independent bound")}}
  for(let [which,bb] of [["shared",shared],["independent",inds]]){let stats=classify(p,bb);for(let key of Object.keys(stats))near(stats[key],arm[which].stats[key],"classification")}
  near(arm.scenarios.length,25,"grid");ok(new Set(arm.scenarios.map(x=>x.u+"|"+x.l)).size===25,"unique grid");
  for(let s of arm.scenarios){scenarioCount++;let e=c.rows.map(x=>Math.log(expRatio(x.PF,g,L,k,s.u,s.l))),q=c.rows.map((x,i)=>x.y-e[i]);for(let i=0;i<c.n;i++){near(e[i],s.ell[i],"exposure");near(q[i],s.res[i],"residual")}
   let correct=0,wrong=0,ties=0,tieTraits=0,reversed=0,originalTies=0;
   for(let x of p){contrastCount++;let d=sg(q[x.i]-q[x.j]);if(!x.lowPF)tieTraits++;else if(!d)ties++;else if(d===x.lowPF)correct++;else wrong++;if(sg(x.delta)*d===-1)reversed++;if(!sg(x.delta))originalTies++}
   for(let [key,val] of Object.entries({correct,wrong,ties,traitTies:tieTraits,reversed,originalTies}))near(val,s.stats[key],"scenario tally");near((correct+.5*ties)/(p.length-tieTraits)||0,s.stats.concordance,"concordance");near(Math.exp(Math.max(...e)-Math.min(...e)),s.maxDifferentialExposure,"differential");
  }
  let f=arm.scenarios.find(x=>x.u===0&&x.l===0);near(f.maxDifferentialExposure,arm.front.maxDifferentialExposure,"front");
 }
 const tr=input.trophic.species,prey=input.trophic.prey,obs=tr[0].ratio/tr[1].ratio;
 near(obs,result.trophic.observedBatContrast,"bat ratio");near(prey[0].upper*prey[1].lower/(prey[0].lower*prey[1].upper),result.trophic.preyContrast,"prey ratio");
 for(let s of result.trophic.scenarios){let g=geometries[s.geometry],d=[];for(let c of s.cases){let f=expRatio(tr[0].PF,g,s.L,s.k,c.u,c.l)/expRatio(tr[1].PF,g,s.L,s.k,c.u,c.l);near(f,c.differential,"trophic differential");near(obs/f,c.residual,"trophic residual");d.push(f)}
  let lo=Math.min(...d),hi=Math.max(...d),lo2=expRatio(tr[0].PF,g,s.L,s.k,180,0)/expRatio(tr[1].PF,g,s.L,s.k,0,180),hi2=expRatio(tr[0].PF,g,s.L,s.k,0,180)/expRatio(tr[1].PF,g,s.L,s.k,180,0);
  for(let [a,b] of [[s.shared[0],lo],[s.shared[1],hi],[s.sharedResidual[0],obs/hi],[s.sharedResidual[1],obs/lo],[s.independent[0],lo2],[s.independent[1],hi2],[s.independentResidual[0],obs/hi2],[s.independentResidual[1],obs/lo2]])near(a,b,"trophic interval");
 }
 return {checks,maxAbsError:max,scenarioCount,contrastCount,scope:"Saved ledger replay using independently computed radius powers, alternate interpolation, shared corners vs independent orientation bounds, counts and ratio identities. Not independent primary data or ecological validation."};
}
if(require.main===module){let fs=require('node:fs');let [i,r,...l]=process.argv.slice(2,6).map(f=>JSON.parse(fs.readFileSync(f,'utf8')));console.log(JSON.stringify(audit(i,r,l),null,2))}module.exports=audit;
