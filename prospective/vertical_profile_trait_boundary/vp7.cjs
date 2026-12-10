// node vp7.cjs VP7_INPUT.json > VP7_RESULT.json
function run(inp){
 const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,sg=x=>Math.abs(x)<1e-12?0:Math.sign(x);
 let checks=0,maxerror=0;const ok=(x,m)=>{checks++;if(!x)throw Error(m)},near=(a,b,m)=>{let e=Math.abs(a-b);maxerror=Math.max(e,maxerror);ok(Number.isFinite(e)&&e<1e-9,m)};
 const clean=x=>{
  const t=x.traits.filter(r=>r.f&&Number.isFinite(r.f.AR)&&Number.isFinite(r.f.PF));
  if(t.length>1){for(const r of t)for(const a of ["AR","PF"])near(r.f[a],t[0].f[a],"duplicate trait identity")}
  if(!t.length)return null;
  return {AR:t[0].f.AR,PF:t[0].f.PF,traitSource:t.map(r=>r.source),provenance:t.map(r=>r.provenance)}
 };
 function panel(name,{h=.5,eCut=10,tCut=10,full=false,excludeComplex=false}={}){
  if(name==="Menzel")return inp.M.filter(x=>!excludeComplex||!x.complex).map(x=>({...x,y:Math.log(x.upper/x.lower),rate:true}));
  let rows=name==="Europe"?inp.E:inp.T;
  return rows.flatMap(x=>{let tr=clean(x),total=sum(x.counts);ok(x.counts.every(v=>Number.isInteger(v)&&v>=0),"valid counts");
   if(!tr||total<(name==="Europe"?eCut:tCut)||(name==="Europe"&&!x.spaced&&eCut!==5))return [];
   let upper=x.counts.at(-1),lower=full&&name==="Europe"?sum(x.counts.slice(0,-1)):x.counts[0];if(name==="Europe"&&upper+lower<5)return [];
   let lowerSmooth=lower+h*(full&&name==="Europe"?4:1),upperSmooth=upper+h;
   let y=Math.log(upperSmooth/lowerSmooth);
   return [{species:x.species,genus:x.species.split("_")[0],upper,lower,total,upperSmooth,lowerSmooth,y,...tr,rate:false}];
  });
 }
 const direction=(r,k)=>k==="PF"?-r[k]:r[k];
 function makePairs(rows,k){let values=rows.map(r=>direction(r,k)),n=rows.length,rank=values.map(x=>(values.filter(y=>y<x).length+(values.filter(y=>y===x).length-1)*.5)/(n-1)),pairs=[];
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let a=rows[i],b=rows[j],x=rank[i]-rank[j],y=a.y-b.y;
    let d={a:a.species,b:b.species,ga:a.genus,gb:b.genus,x,y,correct:sg(x)*sg(y),within:a.genus===b.genus};
    if(a.rate){let lo=r=>Math.log((r.upper-.005)/(r.lower+.005)),hi=r=>Math.log((r.upper+.005)/(r.lower-.005));d.rounding=[lo(a)-hi(b),hi(a)-lo(b)];ok(d.rounding[0]<=y+1e-12&&y<=d.rounding[1]+1e-12,"rounding enclosure")}
    pairs.push(d);
   }
   ok(pairs.length===n*(n-1)/2,"pair number");return pairs;
 }
 function direct(pairs){let p=pairs.filter(x=>sg(x.x)),n=p.length,yes=p.filter(x=>x.correct===1).length,no=p.filter(x=>x.correct===-1).length,tie=p.filter(x=>!x.correct).length;
   ok(n===yes+no+tie,"pair count");
   return {n,traitTies:pairs.length-n,correct:yes,wrong:no,ties:tie,concordance:n?(yes+.5*tie)/n:null}
 }
 function bounded(pairs,K,rounding=false){let p=pairs.filter(x=>sg(x.x)),eps=2*Math.log(K),yes=0,no=0,unknown=0;for(let r of p){let [lo,hi]=rounding&&r.rounding?r.rounding:[r.y,r.y];lo-=eps;hi+=eps;let s=lo>1e-12?1:hi< -1e-12?-1:0;if(!s)unknown++;else if(s===sg(r.x))yes++;else no++}ok(yes+no+unknown===p.length,"bound counts");return {K,rounding,correct:yes,wrong:no,unresolved:unknown}}
 function describe(rows,k){let genera=[...new Set(rows.map(x=>x.genus))];if(rows.length<4||genera.length<3)return {status:"SUPPORT_STOP",n:rows.length,genera:genera.length,rows};
   let pairs=makePairs(rows,k);let loo=genera.map(g=>({genus:g,...direct(pairs.filter(x=>x.ga!==g&&x.gb!==g))}));
   return {status:"EXECUTED",n:rows.length,genera:genera.length,rows,pairs,all:direct(pairs),within:direct(pairs.filter(x=>x.within)),different:direct(pairs.filter(x=>!x.within)),loo,conditional:[1,1.5,2,3,4].map(K=>bounded(pairs,K)),rounding:rows[0].rate?[1,1.5,2,3,4].map(K=>bounded(pairs,K,true)):null};
 }
 function fit(ds,held,k,unconstrained=false){
  const tr=Object.entries(ds).filter(([n,d])=>n!==held&&d.status==="EXECUTED"),te=ds[held];if(te.status!=="EXECUTED"||!tr.length)return {status:"SUPPORT_STOP"};
  let xx=mean(tr.map(([n,d])=>mean(d.pairs.map(p=>p.x*p.x)))),xy=mean(tr.map(([n,d])=>mean(d.pairs.map(p=>p.x*p.y))));
  let b0=xy/(xx+.1),b=unconstrained?b0:Math.max(0,b0);
  if(unconstrained||b>0)near((xx+.1)*b,xy,"ridge stationarity");else ok(xy<=1e-12,"nonnegative KKT");
  const score=ps=>{let N=mean(ps.map(p=>p.y*p.y)),M=mean(ps.map(p=>(p.y-b*p.x)**2));return {n:ps.length,N,M,gain:N-M,relative:N>0?1-M/N:null,accuracy:mean(ps.map(p=>{let a=sg(b*p.x),c=sg(p.y);return a===0||c===0?.5:+(a===c)}))}};
  let genera=[...new Set(te.rows.map(x=>x.genus))];
  let deletion=genera.map(g=>({genus:g,...score(te.pairs.filter(x=>x.ga!==g&&x.gb!==g))}));
  return {status:"EXECUTED",b,b0,train:tr.map(x=>x[0]),...score(te.pairs),deletion,rows:te.pairs.map(p=>({...p,pred:b*p.x}))};
 }
 const settings=[{name:"primary"},{name:"e5",eCut:5},{name:"e20",eCut:20},{name:"forestLower",full:true},{name:"t20",tCut:20},{name:"t100",tCut:100},{name:"h025",h:.25},{name:"h1",h:1},{name:"noComplex",excludeComplex:true}];
 let arms=[];
 for(let setting of settings){let panels=Object.fromEntries(["Europe","Guiana","Menzel"].map(n=>[n,panel(n,setting)])),D={AR:Object.fromEntries(Object.entries(panels).map(([n,r])=>[n,describe(r,"AR")])),PF:Object.fromEntries(["Europe","Guiana"].map(n=>[n,describe(panels[n],"PF")])),WL:{Menzel:describe(panels.Menzel,"WL")}},held={};
  for(let k of ["AR","PF"]){held[k]={};for(let n of Object.keys(D[k]))held[k][n]={constrained:fit(D[k],n,k),unconstrained:fit(D[k],n,k,true)}}
  const strict={Europe:D.AR.Europe,Guiana:D.AR.Guiana};held.AR_strict=Object.fromEntries(Object.keys(strict).map(n=>[n,{constrained:fit(strict,n,"AR"),unconstrained:fit(strict,n,"AR",true)}]));
  arms.push({setting,panels,D,held});
 }
 return {version:"VP7",checks,maxerror,arms};
}
if(require.main===module){let x=JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8'));console.log(JSON.stringify(run(x)))}module.exports=run;
