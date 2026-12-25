// node v2_local_structure.cjs italy_passes.csv italy_structure_prey.csv > v2_local_structure_result.json
const fs=require('node:fs');
function analyze(passcsv,envcsv){
 const assert=(x,m)=>{if(!x)throw Error(m)},mean=a=>a.reduce((s,v)=>s+v,0)/a.length,dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0),sig=x=>x>=0?1/(1+Math.exp(-x)):Math.exp(x)/(1+Math.exp(x)),soft=x=>Math.max(x,0)+Math.log1p(Math.exp(-Math.abs(x)));
 function csv(s){let [head,...rows]=s.trim().split(/\r?\n/),c=head.split(",");return rows.map(l=>Object.fromEntries(l.split(",").map((v,i)=>[c[i],v])))}
 function solve(A,b){let M=A.map((r,i)=>[...r,b[i]]),n=b.length;for(let k=0;k<n;k++){let p=k;for(let i=k+1;i<n;i++)if(Math.abs(M[i][k])>Math.abs(M[p][k]))p=i;[M[k],M[p]]=[M[p],M[k]];assert(Math.abs(M[k][k])>1e-13,"singular");for(let i=k+1;i<n;i++){let r=M[i][k]/M[k][k];for(let j=k;j<=n;j++)M[i][j]-=r*M[k][j]}}let x=Array(n).fill(0);for(let i=n-1;i>=0;i--){let v=M[i][n];for(let j=i+1;j<n;j++)v-=M[i][j]*x[j];x[i]=v/M[i][i]}return x}
 const obs=csv(passcsv),env=csv(envcsv),plots=new Map,rows=new Map;
 assert(obs.length===680&&env.length===40&&obs.reduce((s,r)=>s+ +r.passes,0)===1301,"source size");
 for(let r of env){assert(["ground","canopy"].includes(r.layer),"layer");if(!plots.has(r.plot))plots.set(r.plot,{});let p=plots.get(r.plot);assert(!p[r.layer],"env duplicate");p[r.layer]=r}
 for(let [id,p] of plots){assert(p.ground&&p.canopy,"missing layer");let keys=["Mean_tree_height_m","Mean_basal_area_m2_ha","Mean_DBH_cm"];assert(keys.every(k=>p.ground[k]===p.canopy[k]),"stand mismatch");p.group=keys.map(k=>p.ground[k]).join("|");p.H=+p.ground.Mean_tree_height_m;p.O=+p.canopy.open_sky_pct- +p.ground.open_sky_pct;assert(Number.isFinite(p.H)&&Number.isFinite(p.O),"env values")}
 assert(plots.size===20&&new Set([...plots.values()].map(p=>p.group)).size===11,"plot support");
 for(let r of obs.filter(r=>r.exact_species==="True")){let k=r.plot+"|"+r.taxon,p=plots.get(r.plot);assert(p&&["ground","canopy"].includes(r.layer),"record");if(!rows.has(k))rows.set(k,{plot:r.plot,species:r.taxon,group:p.group,H:p.H,O:p.O});let v=rows.get(k);assert(v[r.layer]===undefined&&Number.isInteger(+r.passes)&&+r.passes>=0,"bad counts");v[r.layer]=+r.passes}
 let all=[...rows.values()].map(r=>{assert(r.ground!==undefined&&r.canopy!==undefined,"missing");return {...r,n:r.ground+r.canopy,y:r.ground+r.canopy?r.canopy/(r.ground+r.canopy):null}});
 assert(all.length===200,"exact species panel");
 function weights(rows){let groups=[...new Set(rows.map(r=>r.group))],gp=new Map,pp=new Map;for(let r of rows){if(!gp.has(r.group))gp.set(r.group,new Set);gp.get(r.group).add(r.plot);pp.set(r.plot,(pp.get(r.plot)||0)+1)}return rows.map(r=>1/(groups.length*gp.get(r.group).size*pp.get(r.plot)))}
 function fit(train,test,sp,features){let trainplots=[...new Map(train.map(r=>[r.plot,r])).values()],mu=features.map(k=>mean(trainplots.map(r=>r[k]))),sd=features.map((k,j)=>Math.sqrt(mean(trainplots.map(r=>(r[k]-mu[j])**2))));assert(sd.every(v=>v>1e-10),"zero feature");
  let n=1+sp.length+features.length,pen=[.02,...sp.map(()=>.03/sp.length),...features.map(()=>.1)],basis=r=>[1,...sp.map(s=>+(r.species===s)),...features.map((k,j)=>(r[k]-mu[j])/sd[j])],w=weights(train),X=train.map(basis);assert(Math.abs(w.reduce((a,b)=>a+b,0)-1)<1e-12,"weights");
  function obj(v){let g=v.map((x,j)=>pen[j]*x),h=Array.from({length:n},(_,j)=>Array.from({length:n},(_,k)=>j===k?pen[j]:0)),loss=.5*dot(v,g);
   for(let i=0;i<X.length;i++){let eta=dot(X[i],v),p=sig(eta),d=w[i]*(p-train[i].y),curv=w[i]*p*(1-p);loss+=w[i]*(soft(eta)-train[i].y*eta);for(let j=0;j<n;j++){g[j]+=d*X[i][j];for(let k=0;k<n;k++)h[j][k]+=curv*X[i][j]*X[i][k]}}return {loss,g,h}}
  let v=Array(n).fill(0),o=obj(v),iter=0;for(;iter<100&&Math.max(...o.g.map(Math.abs))>1e-10;iter++){let d=solve(o.h,o.g),s=1,u,oo;for(let j=0;j<50;j++){u=v.map((x,i)=>x-s*d[i]);oo=obj(u);if(oo.loss<=o.loss+1e-14)break;s*=.5}v=u;o=oo}
  let grad=Math.max(...o.g.map(Math.abs)),fd=0;for(let j=0;j<n;j++){let aa=v.slice(),bb=v.slice();aa[j]+=1e-5;bb[j]-=1e-5;fd=Math.max(fd,Math.abs((obj(aa).loss-obj(bb).loss)/2e-5-o.g[j]))}assert(grad<1e-8&&fd<1e-8,"optimization");
  return {pred:test.map(r=>sig(dot(basis(r),v))),grad,fd,iter,beta:v,mu,sd}}
 function rng(seed){let s=seed>>>0;return ()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296}}
 function quant(a,p){let b=a.slice().sort((x,y)=>x-y),j=(b.length-1)*p,i=Math.floor(j);return b[i]+(j-i)*(b[Math.min(i+1,b.length-1)]-b[i])}
 const results=[],predictions=[],checks=[],fitout=[],names=["M0","M1","H","O","HO"],features=[null,[],["H"],["O"],["H","O"]];
 for(let cutoff of [1,2,5]){let p=all.filter(r=>r.n>=cutoff),sp=[...new Set(p.map(r=>r.species))].filter(s=>new Set(p.filter(r=>r.species===s).map(r=>r.group)).size>=3).sort();p=p.filter(r=>sp.includes(r.species));let groups=[...new Set(p.map(r=>r.group))].sort();assert(p.length==={1:52,2:36,5:25}[cutoff],"count");let preds=[];
  for(let g of groups){let test=p.filter(r=>r.group===g),train=p.filter(r=>r.group!==g);assert(test.every(r=>new Set(train.filter(t=>t.species===r.species).map(t=>t.group)).size>=2),"support");
   for(let j=0;j<names.length;j++){let f=j===0?{pred:test.map(()=>.5)}:fit(train,test,sp,features[j]);if(j){checks.push({cutoff,group:g,model:names[j],grad:f.grad,fd:f.fd});fitout.push({cutoff,group:g,model:names[j],beta:f.beta,mu:f.mu,sd:f.sd,iter:f.iter})}
    test.forEach((r,i)=>{let q=f.pred[i];assert(q>0&&q<1,"probability");let loss=-r.y*Math.log(q)-(1-r.y)*Math.log1p(-q);preds.push({...r,cutoff,model:names[j],q,loss})})}}
  let bygroup=groups.map(g=>{let d={group:g};for(let m of names){let a=preds.filter(r=>r.model===m&&r.group===g);let pl=[...new Set(a.map(r=>r.plot))];d[m]=mean(pl.map(t=>mean(a.filter(r=>r.plot===t).map(r=>r.loss))))}return d});
  let scores=Object.fromEntries(names.map(m=>[m,mean(bygroup.map(r=>r[m]))])),delta=0;for(let m of names){let pp=preds.filter(r=>r.model===m),w=weights(pp);delta=Math.max(delta,Math.abs(dot(pp.map(r=>r.loss),w)-scores[m]))}
  let rnd=rng(20261202),contrasts={};for(let m of ["H","O","HO"]){let g=bygroup.map(r=>r.M1-r[m]),boot=Array.from({length:10000},()=>mean(g.map(()=>g[Math.floor(rnd()*g.length)]))),omit=g.map((_,i)=>mean(g.filter((_,j)=>i!==j)));contrasts[m]={gain:mean(g),interval:[quant(boot,.025),quant(boot,.975)],positive_groups:g.filter(x=>x>0).length,omit_range:[Math.min(...omit),Math.max(...omit)],beats_M0:scores[m]<scores.M0};}
  let species=sp.map(s=>{let r=preds.filter(r=>r.species===s),out={species:s,n:r.length/5,groups:new Set(r.map(r=>r.group)).size};for(let m of names){let a=r.filter(r=>r.model===m),gs=[...new Set(a.map(t=>t.group))];out[m]=mean(gs.map(g=>mean(a.filter(t=>t.group===g).map(t=>t.loss))))}return out});
  results.push({cutoff,panels:p.length,plots:new Set(p.map(r=>r.plot)).size,groups:groups.length,species_count:sp.length,scores,contrasts,bygroup,species,score_replay_error:delta,primary_pass:sp.length>=3&&groups.length>=6&&contrasts.HO.gain>0&&contrasts.HO.interval[0]>0&&contrasts.HO.positive_groups>=Math.ceil(.8*groups.length)&&contrasts.HO.omit_range[0]>0&&contrasts.HO.beats_M0});
  predictions.push(...preds)
 }
 return {results,predictions,fitout,audit:{fits:checks.length,max_gradient:Math.max(...checks.map(r=>r.grad)),max_finite_difference:Math.max(...checks.map(r=>r.fd)),max_score_replay:Math.max(...results.map(r=>r.score_replay_error))}}
}
console.log(JSON.stringify(analyze(fs.readFileSync(process.argv[2],'utf8'),fs.readFileSync(process.argv[3],'utf8')),null,2));
