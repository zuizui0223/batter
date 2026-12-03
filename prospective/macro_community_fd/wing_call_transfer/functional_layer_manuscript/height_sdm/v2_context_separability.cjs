// node v2_context_separability.cjs belarus_matched_nights.csv
const fs=require('node:fs');
function analyze(csv){
 const assert=(x,m)=>{if(!x)throw Error(m)},mean=a=>a.reduce((s,v)=>s+v,0)/a.length,dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
 const [header,...lines]=csv.trim().split(/\r?\n/),cols=header.split(","),rows=lines.map(l=>Object.fromEntries(l.split(",").map((v,i)=>[cols[i],v])));
 const sp=["Pnat","Ppyg","Vmur","Mnat","Mdas","Bbar","Mdau","Ppip","Enil","Nlei","Nnoc","Eser","Malc"],ctx=["closed canopy","gap"],layers=["low","mid","high"],dates=[...new Set(rows.map(r=>r.date))].sort();
 assert(rows.length===42&&dates.length===7&&rows.every(r=>r.plot_def==="E1"&&r.habitat==="oak"),"source");
 const pairs=[];
 for(let d of dates){let z=rows.filter(r=>r.date===d);assert(z.length===6,"date");for(let s of sp){let counts=ctx.map(c=>layers.map(l=>{let a=z.filter(r=>r.structure===c&&r.height===l);assert(a.length===1,"complete context");let v=Number(a[0][s]);assert(Number.isInteger(v)&&v>=0,"counts");return v}));pairs.push({date:d,species:s,counts,totals:counts.map(a=>a.reduce((x,y)=>x+y,0))})}}
 const support=[1,2,5].map(k=>({cutoff:k,all:sp.map(s=>({species:s,paired_dates:pairs.filter(r=>r.species===s&&Math.min(...r.totals)>=k).map(r=>r.date)}))}));
 const B=[[-1/Math.sqrt(2),-1/Math.sqrt(6)],[1/Math.sqrt(2),-1/Math.sqrt(6)],[0,2/Math.sqrt(6)]];
 function solve(A,b){let M=A.map((r,i)=>[...r,b[i]]),n=b.length;for(let k=0;k<n;k++){let p=k;for(let i=k+1;i<n;i++)if(Math.abs(M[i][k])>Math.abs(M[p][k]))p=i;[M[p],M[k]]=[M[k],M[p]];assert(Math.abs(M[k][k])>1e-13,"singular");for(let i=k+1;i<n;i++){let t=M[i][k]/M[k][k];for(let j=k;j<=n;j++)M[i][j]-=t*M[k][j]}}let x=Array(n).fill(0);for(let i=n-1;i>=0;i--){let v=M[i][n];for(let j=i+1;j<n;j++)v-=M[i][j]*x[j];x[i]=v/M[i][i]}return x}
 function weights(rows){let ds=new Set(rows.map(r=>r.date)),counts={};for(let r of rows)counts[r.date]=(counts[r.date]||0)+1;return rows.map(r=>1/(ds.size*counts[r.date]));}
 function fit(train,test,species,model){
  let nsp=species.length,term=1+nsp+(model>=2?1:0)+(model>=3?nsp:0),n=2*term;
  const penalties=[.02,...species.map(()=>.03/nsp),...(model>=2?[.1]:[]),...(model>=3?species.map(()=>.1/nsp):[])].flatMap(v=>[v,v]);
  function basis(r){let j=species.indexOf(r.species);let z=[1,...species.map((_,i)=>+(i===j)),...(model>=2?[+r.gap]:[]),...(model>=3?species.map((_,i)=>+(r.gap&&i===j)):[])];return B.map(v=>z.flatMap(a=>v.map(b=>a*b)))}
  let X=train.map(basis),w=weights(train);assert(Math.abs(w.reduce((a,b)=>a+b,0)-1)<1e-12,"weights");
  const probs=eta=>{let m=Math.max(...eta),e=eta.map(v=>Math.exp(v-m)),s=e.reduce((a,b)=>a+b,0);return e.map(v=>v/s)};
  function obj(beta){let g=beta.map((x,i)=>penalties[i]*x),h=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?penalties[i]:0)),loss=.5*dot(beta,g);for(let i=0;i<X.length;i++){let q=probs(X[i].map(v=>dot(v,beta))),y=train[i].y;loss-=w[i]*dot(y,q.map(Math.log));let av=Array.from({length:n},(_,j)=>q.reduce((s,v,k)=>s+v*X[i][k][j],0));for(let j=0;j<n;j++){g[j]+=w[i]*q.reduce((s,v,k)=>s+(v-y[k])*X[i][k][j],0);for(let k=0;k<n;k++){h[j][k]+=w[i]*q.reduce((s,v,l)=>s+v*(X[i][l][j]-av[j])*(X[i][l][k]-av[k]),0)}}}return {loss,g,h}}
  let beta=Array(n).fill(0),o=obj(beta),it=0;for(;it<100&&Math.max(...o.g.map(Math.abs))>1e-10;it++){let step=solve(o.h,o.g),a=1,v,z;for(let k=0;k<50;k++){v=beta.map((b,j)=>b-a*step[j]);z=obj(v);if(z.loss<=o.loss+1e-14)break;a*=.5}beta=v;o=z}
  let grad=Math.max(...o.g.map(Math.abs)),fd=0;for(let i=0;i<n;i++){let a=beta.slice(),b=beta.slice();a[i]+=1e-5;b[i]-=1e-5;fd=Math.max(fd,Math.abs((obj(a).loss-obj(b).loss)/2e-5-o.g[i]))}assert(grad<1e-8&&fd<1e-8,"optimization");
  return {pred:test.map(r=>probs(basis(r).map(v=>dot(v,beta)))),beta,grad,fd,it}
 }
 const predictions=[],fits=[],results=[];
 for(let cut of [1,2,5]){let roster=support.find(r=>r.cutoff===cut).all.filter(r=>r.paired_dates.length>=3).map(r=>r.species),p=pairs.filter(r=>roster.includes(r.species)&&Math.min(...r.totals)>=cut);if(roster.length<2){results.push({cutoff:cut,status:"SUPPORT_STOP",roster,paired_species_nights:p.length});continue}
 let a=p.flatMap(r=>ctx.map((c,j)=>({date:r.date,species:r.species,gap:j===1,context:c,counts:r.counts[j],y:r.counts[j].map(v=>v/r.totals[j])}))),ds=[...new Set(a.map(r=>r.date))].sort(),pp=[];
 for(let d of ds){let train=a.filter(r=>r.date!==d),test=a.filter(r=>r.date===d);assert(test.every(r=>new Set(train.filter(t=>t.species===r.species).map(t=>t.date)).size>=2),"training dates");for(let m=0;m<=3;m++){let z=m===0?{pred:test.map(()=>[1/3,1/3,1/3])}:fit(train,test,roster,m);if(m)fits.push({cutoff:cut,date:d,model:m,beta:z.beta,grad:z.grad,fd:z.fd,iterations:z.it});test.forEach((r,i)=>{let q=z.pred[i];assert(Math.abs(q.reduce((x,y)=>x+y,0)-1)<1e-12&&q.every(v=>v>0),"simplex");pp.push({...r,cutoff:cut,model:m,q,loss:-dot(r.y,q.map(Math.log))})})}}
 let bydate=ds.map(d=>({date:d,...Object.fromEntries([0,1,2,3].map(m=>["M"+m,mean(pp.filter(r=>r.date===d&&r.model===m).map(r=>r.loss))]))})),scores=Object.fromEntries([0,1,2,3].map(m=>["M"+m,mean(bydate.map(r=>r["M"+m]))]));
 let err=0;for(let m=0;m<=3;m++){let r=pp.filter(r=>r.model===m),w=weights(r);err=Math.max(err,Math.abs(dot(w,r.map(r=>r.loss))-scores["M"+m]))}
 let seed=20261203,rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296},qt=(x,p)=>{x=x.slice().sort((a,b)=>a-b);let z=(x.length-1)*p,i=Math.floor(z);return x[i]+(z-i)*(x[Math.min(i+1,x.length-1)]-x[i])};
 let contrasts={};for(let [old,neu] of [["M1","M2"],["M2","M3"],["M0","M2"],["M0","M3"]]){let v=bydate.map(r=>r[old]-r[neu]),boot=Array.from({length:10000},()=>mean(v.map(()=>v[Math.floor(rand()*v.length)]))),omit=v.map((_,i)=>mean(v.filter((_,j)=>i!==j)));contrasts[neu+"_minus_"+old]={gain:mean(v),positive_dates:v.filter(x=>x>0).length,interval:[qt(boot,.025),qt(boot,.975)],omit_range:[Math.min(...omit),Math.max(...omit)]}}
 results.push({cutoff:cut,status:"DESCRIPTIVE_ONLY",roster,paired_species_nights:p.length,contexts:a.length,dates:ds.length,scores,bydate,contrasts,score_replay_error:err});predictions.push(...pp)
 }
 return {support,results,fits,predictions,audit:{optimized_fits:fits.length,max_gradient:Math.max(...fits.map(r=>r.grad)),max_finite_difference:Math.max(...fits.map(r=>r.fd)),max_score_replay:Math.max(...results.filter(r=>r.scores).map(r=>r.score_replay_error))}}
}
console.log(JSON.stringify(analyze(fs.readFileSync(process.argv[2],'utf8')),null,2));
