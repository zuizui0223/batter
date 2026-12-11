function run(traitText,fieldText,dietText){
 const avg=a=>a.length?a.reduce((s,v)=>s+v,0)/a.length:null,sum=a=>a.reduce((s,v)=>s+v,0),uniq=a=>[...new Set(a)],gen=s=>s.split("_")[0],fact=n=>{let x=1;for(let i=2;i<=n;i++)x*=i;return x};
 function csv(s){let rows=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else v+=c}else if(c==='"')q=true;else if(c===","){r.push(v);v=""}else if(c==="\n"){r.push(v.replace(/\r$/,""));if(r.some(x=>x.trim()))rows.push(r);r=[];v=""}else v+=c}if(v||r.length){r.push(v);if(r.some(x=>x.trim()))rows.push(r)}let h=rows.shift();if(q||rows.some(x=>x.length!==h.length))throw Error("csv");return rows.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))}
 const raw=JSON.parse(traitText).source.roster;
 const t=raw.map(r=>({s:r.species,v:r.vouchers,x:[Math.log(r.LD3/r.FL),Math.log(r.LD5/r.FL),Math.log(r.PF)]}));if(t.length!==36||uniq(t.map(x=>x.s)).length!==36||t.some(r=>!r.x.every(Number.isFinite)))throw Error("trait source");const scales=[0,1,2].map(j=>{let a=t.map(r=>r.x[j]),m=avg(a);return Math.sqrt(avg(a.map(x=>(x-m)**2)))});
 for(let r of t)r.x=r.x.map((x,j)=>x/scales[j]);const tm=new Map(t.map(r=>[r.s,r])),pan=new Map;
 for(let r of csv(fieldText)){if(r.method!=="capture"||r.forest==="PedrasGrandes"||!tm.has(r.species)||+r.records<5)continue;const l=+r.low,h=+r.high,n=+r.records,e=+r.effort_ratio;if(!Number.isInteger(l)||!Number.isInteger(h)||l<0||h<0||l+h!==n||!(e>0))throw Error("count");let key=r.forest+"|"+r.condition;if(!pan.has(key))pan.set(key,{key,forest:r.forest,condition:r.condition,rows:[]});pan.get(key).rows.push({s:r.species,l,h,n,e,q:h/(h+e*l)})}
 const panels=[...pan.values()].sort((a,b)=>a.key.localeCompare(b.key));for(let p of panels)if(uniq(p.rows.map(r=>r.s)).length!==p.rows.length||p.rows.some(r=>Math.abs(r.e-p.rows[0].e)>1e-9))throw Error("panel");
 const audit={solves:0,augmentations:0,checks:0,maxMassError:0,maxDualGap:0,maxReducedViolation:0,bruteChecks:0,maxBruteGap:0};
 function check(a,b,tol=1e-8){let d=Math.abs(a-b);if(!Number.isFinite(d)||d>tol)throw Error("numeric "+a+" "+b);audit.checks++;audit.maxMassError=Math.max(audit.maxMassError,d)}
 function transport(delta,C,details=false,brute=false){
   let loss=[],gain=[],tv=sum(delta.filter(x=>x>0));for(let i=0;i<delta.length;i++){if(delta[i]<-1e-14)loss.push([i,-delta[i]/tv]);if(delta[i]>1e-14)gain.push([i,delta[i]/tv])}if(!loss.length||!gain.length)throw Error("empty flow");
   check(sum(loss.map(x=>x[1])),1);check(sum(gain.map(x=>x[1])),1);
   let L=loss.length,G=gain.length,N=L+G+2,S=N-2,T=N-1,adj=Array.from({length:N},()=>[]),edges=[],pot=Array(N).fill(0),flow=0,obj=0,steps=0;
   function add(u,v,cap,c){let a={to:v,rev:adj[v].length,cap,c},b={to:u,rev:adj[u].length,cap:0,c:-c};adj[u].push(a);adj[v].push(b);return a}
   for(let i=0;i<L;i++)add(S,i,loss[i][1],0);
   for(let j=0;j<G;j++)add(L+j,T,gain[j][1],0);
   for(let i=0;i<L;i++)for(let j=0;j<G;j++)edges.push({i,j,e:add(i,L+j,2,C[loss[i][0]][gain[j][0]])});
   while(flow<1-1e-11){if(++steps>1000)throw Error("iterations");let d=Array(N).fill(Infinity),pv=Array(N).fill(-1),pe=Array(N).fill(-1);d[S]=0;
     if(brute){for(let z=0;z<N-1;z++){let changed=false;for(let u=0;u<N;u++){if(!Number.isFinite(d[u]))continue;for(let k=0;k<adj[u].length;k++){let e=adj[u][k];if(e.cap<=1e-13)continue;let nd=d[u]+e.c;if(nd<d[e.to]-1e-12){d[e.to]=nd;pv[e.to]=u;pe[e.to]=k;changed=true}}}if(!changed)break}}
     else {let used=Array(N).fill(false);for(let z=0;z<N;z++){let u=-1;for(let i=0;i<N;i++)if(!used[i]&&(u<0||d[i]<d[u]))u=i;if(u<0||!Number.isFinite(d[u]))break;used[u]=true;if(u===T)break;for(let k=0;k<adj[u].length;k++){let e=adj[u][k];if(e.cap<=1e-13||used[e.to])continue;let rc=e.c+pot[u]-pot[e.to];if(rc<-1e-8)throw Error("negative reduced "+rc);let nd=d[u]+Math.max(0,rc);if(nd<d[e.to]-1e-12){d[e.to]=nd;pv[e.to]=u;pe[e.to]=k}}}if(!Number.isFinite(d[T]))throw Error("no path");for(let i=0;i<N;i++)pot[i]+=Math.min(d[i],d[T]);}
     if(pv[T]<0)throw Error("no path");let amount=1-flow,guard=0;for(let v=T;v!==S;v=pv[v]){if(++guard>N||pv[v]<0)throw Error("path cycle");amount=Math.min(amount,adj[pv[v]][pe[v]].cap)}if(amount<=1e-13)throw Error("small aug");for(let v=T;v!==S;v=pv[v]){let e=adj[pv[v]][pe[v]];e.cap-=amount;adj[v][e.rev].cap+=amount;obj+=amount*e.c}flow+=amount;
   }
   let f=[],ls=Array(L).fill(0),gs=Array(G).fill(0),pr=0;for(let {i,j,e} of edges){let x=adj[L+j][e.rev].cap;if(x>1e-13){ls[i]+=x;gs[j]+=x;pr+=x*C[loss[i][0]][gain[j][0]];if(details)f.push([loss[i][0],gain[j][0],x])}}
   check(flow,1);check(pr,obj);for(let i=0;i<L;i++)check(ls[i],loss[i][1]);for(let j=0;j<G;j++)check(gs[j],gain[j][1]);
   if(!brute){let dual=sum(gain.map((v,j)=>v[1]*pot[L+j]))-sum(loss.map((v,i)=>v[1]*pot[i]));let gap=Math.abs(pr-dual);audit.maxDualGap=Math.max(audit.maxDualGap,gap);if(gap>1e-8)throw Error("dual gap "+gap);for(let u=0;u<N;u++)for(let e of adj[u])if(e.cap>1e-12){let bad=Math.max(0,-(e.c+pot[u]-pot[e.to]));audit.maxReducedViolation=Math.max(audit.maxReducedViolation,bad);if(bad>1e-8)throw Error("dual feasible")}}
   audit.solves++;audit.augmentations+=steps;return {cost:pr,flow:f,tv};
 }
 function permute(a){if(a.length<=1)return [a.slice()];let o=[];for(let i=0;i<a.length;i++)for(let b of permute(a.filter((_,j)=>j!==i)))o.push([a[i],...b]);return o}
 function rng(seed){let a=seed>>>0;return ()=>{a^=a<<13;a^=a>>>17;a^=a<<5;return (a>>>0)/4294967296}}
 function seed(s){let h=2166136261;for(let c of s)h=Math.imul(h^c.charCodeAt(0),16777619);return h>>>0||1}
 function shuffle(a,r){a=a.slice();for(let i=a.length-1;i>0;i--){let j=Math.floor(r()*(i+1));[a[i],a[j]]=[a[j],a[i]]}return a}
 function perms(sp,restricted,key){let n=sp.length,idx=Array.from({length:n},(_,i)=>i),groups=restricted?uniq(sp.map(gen)).map(g=>idx.filter(i=>gen(sp[i])===g)):[idx],total=groups.reduce((s,g)=>s*fact(g.length),1);
  if(total<=120){let a=[idx];for(let g of groups){if(g.length===1)continue;let b=[];for(let v of a)for(let p of permute(g)){let u=v.slice();g.forEach((i,k)=>u[i]=p[k]);b.push(u)}a=b}return {p:a,exact:true,total}}
  let r=rng(seed(key+"|"+(restricted?"genus":"all")));return {p:Array.from({length:499},()=>{let a=idx.slice();for(let g of groups){let b=shuffle(g,r);g.forEach((i,j)=>a[i]=b[j])}return a}),exact:false,total};
 }
 function matrix(sp){let X=sp.map(s=>tm.get(s).x),D=X.map(a=>X.map(b=>Math.hypot(a[0]-b[0],a[1]-b[1])/Math.sqrt(2))),A=X.map(a=>X.map(b=>Math.abs(a[2]-b[2]))),J=D.map((a,i)=>a.map((d,j)=>Math.hypot(d,A[i][j])/Math.sqrt(2)));return {D,A,J}}
 const diet=new Map();
 for(const r of csv(dietText)){let c=["det_inv","det_vend","det_vect","det_vfish","det_vunk","det_scav","det_fruit","det_nect","det_seed","det_plantother"].map(k=>r[k]);if(c.some(x=>x===undefined||x.trim()===""||!Number.isFinite(+x)||+x<0)||Math.abs(sum(c.map(Number))-100)>1e-8)continue;
   let v=c.map(Number),g=[v[0],sum(v.slice(1,6)),v[6],v[7],sum(v.slice(8,10))],i=g.indexOf(Math.max(...g)),name=g[i]>50?["invertebrate","vertebrate","fruit","nectar","seed_plant"][i]:"mixed";
   if(diet.has(r.species))throw Error("duplicate diet");diet.set(r.species,name);
 }
 const dm=new Map(t.filter(r=>diet.has(r.s)).map(r=>[r.s,diet.get(r.s)]));
 if(dm.size!==28)throw Error("diet support "+dm.size);
 const info={fits:0,fitIterations:0,maxGradient:0,fitStops:0,predictionChecks:0,maxPredictionError:0,leakageChecks:0,zeroDistance:0,referenceSolves:0,refIdentityChecks:0,maxRefError:0};
 function ck(a,b){let d=Math.abs(a-b);if(!Number.isFinite(d)||d>1e-8)throw Error("identity "+a+" "+b);info.predictionChecks++;info.maxPredictionError=Math.max(info.maxPredictionError,d)}
 function normal(v){let z=sum(v);return z>0?v.map(x=>x/z):null}
 function pLayer(rows,h){return normal(rows.map(r=>h==="L"?r.l:r.h/r.e))}
 function softmax(v){let m=Math.max(...v),p=v.map(x=>Math.exp(x-m));return normal(p)}
 function solve(A,b){let n=b.length,M=A.map((r,i)=>[...r,b[i]]);for(let j=0;j<n;j++){let k=j;for(let i=j+1;i<n;i++)if(Math.abs(M[i][j])>Math.abs(M[k][j]))k=i;if(Math.abs(M[k][j])<1e-14)throw Error("singular");[M[j],M[k]]=[M[k],M[j]];let z=M[j][j];for(let l=j;l<=n;l++)M[j][l]/=z;for(let i=0;i<n;i++)if(i!==j){let u=M[i][j];for(let l=j;l<=n;l++)M[i][l]-=u*M[j][l]}}return M.map(r=>r[n])}
 const fcache=new Map;
 function train(arm,trainpan,held,h,m,lam){
   const key=[arm,held,h,m,lam].join("|");if(fcache.has(key))return fcache.get(key);
   let rows=trainpan.filter(p=>p.forest!==held&&p.rows.length>=2&&pLayer(p.rows,h));
   if(rows.some(p=>p.forest===held))throw Error("leakage");info.leakageChecks+=rows.length;
   let fs=uniq(rows.map(p=>p.forest));if(fs.length<5){info.fitStops++;return null;}
   const sp=uniq(rows.flatMap(p=>p.rows.map(r=>r.s)));
   const feature=(s)=>m==="S"?["s:"+s]:m==="G"?["g:"+gen(s)]:m==="T"?["t:"+dm.get(s)]:["g:"+gen(s),"t:"+dm.get(s)];
   let levels=uniq(sp.flatMap(feature)).sort(),ix=new Map(levels.map((s,i)=>[s,i])),n=levels.length;
   let R=rows.map(p=>({X:p.rows.map(r=>feature(r.s).map(k=>ix.get(k))),y:pLayer(p.rows,h),weight:1/(fs.length*rows.filter(r=>r.forest===p.forest).length)}));ck(sum(R.map(r=>r.weight)),1);
   function obj(b,Hess){let L=.5*lam*sum(b.map(v=>v*v)),g=b.map(v=>lam*v),H=Hess?Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?lam:0)):null;
    for(let r of R){let score=r.X.map(x=>sum(x.map(k=>b[k]))),p=softmax(score),mx=Math.max(...score),logz=mx+Math.log(sum(score.map(v=>Math.exp(v-mx))));L+=r.weight*(logz-sum(score.map((v,i)=>v*r.y[i])));let mu=Array(n).fill(0);
      for(let i=0;i<p.length;i++)for(let k of r.X[i]){g[k]+=r.weight*(p[i]-r.y[i]);mu[k]+=p[i];if(Hess)for(let l of r.X[i])H[k][l]+=r.weight*p[i];}
      if(Hess)for(let i=0;i<n;i++)for(let j=0;j<n;j++)H[i][j]-=r.weight*mu[i]*mu[j];
    }return {L,g,H};}
   let b=Array(n).fill(0),iter=0,z;
   for(;iter<100;iter++){z=obj(b,true);if(Math.max(...z.g.map(Math.abs))<=1e-9)break;let d=solve(z.H,z.g),step=1,dec=sum(z.g.map((x,i)=>x*d[i]));while(step>1e-10&&obj(b.map((x,i)=>x-step*d[i]),false).L>z.L-1e-4*step*dec+1e-14)step*=.5;if(step<=1e-10)break;b=b.map((x,i)=>x-step*d[i]);}
   z=obj(b,false);let gradient=Math.max(...z.g.map(Math.abs));if(gradient>1e-7)throw Error("gradient "+key+" "+gradient);
   info.fits++;info.fitIterations+=iter;info.maxGradient=Math.max(info.maxGradient,gradient);
   const r={key,m,held,h,lambda:lam,levels,b,gradient,nForests:fs.length,nPanels:rows.length,sp,trainForests:fs,feature,predict:(sp)=>{let scores=sp.map(s=>sum(feature(s).map(k=>ix.has(k)?b[ix.get(k)]:0)));return {p:softmax(scores),unsupported:sp.filter(s=>feature(s).some(k=>!ix.has(k)))};}};
   fcache.set(key,r);return r;
 }
 const priorCache=new Map;
 function cost(a,b,C){let d=b.map((v,i)=>v-a[i]),tv=sum(d.filter(v=>v>0));ck(sum(d),0);if(tv<=1e-10){info.zeroDistance++;return {tv:0,W:0};}let z=transport(d,C);ck(z.tv,tv);return {tv,W:z.cost*tv};}
 function buff(a,b,C,pp){let d=cost(a,b,C);if(d.tv===0)return {...d,B:null,ref:null};
   let dt=b.map((v,i)=>v-a[i]),v=[];for(let p of pp.p){let r=transport(dt,p.map(i=>p.map(j=>C[i][j])));v.push(r.cost*d.tv);info.referenceSolves++;}
   let ref=avg(v);if(!(ref>1e-12*d.tv))return {...d,B:null,ref};
   return {...d,B:1-d.W/ref,ref};
 }
 const specifications=[["all_primary",false,5,5,1],["all_count10",false,10,5,1],["all_vouchers2",false,5,5,2],["all_shared7",false,5,7,1],["diet_primary",true,5,5,1],["diet_count10",true,10,5,1],["diet_vouchers2",true,5,5,2],["diet_shared7",true,5,7,1]];
 const arms=[],predictions=[],support=[];
 function meanForest(rows,fields,mode="target"){
   const fs=uniq(rows.flatMap(r=>mode==="target"?[r.target]:[r.target,r.ref]));
   function calc(rows){let fs=uniq(rows.flatMap(r=>mode==="target"?[r.target]:[r.target,r.ref]));let by=fs.map(f=>{let r=rows.filter(x=>mode==="target"?x.target===f:x.target===f||x.ref===f),rr=uniq(r.map(x=>mode==="target"?x.ref:(x.target===f?x.ref:x.target)));return {forest:f,...Object.fromEntries(fields.map(k=>[k,avg(rr.map(b=>avg(r.filter(x=>mode==="target"?x.ref===b:x.ref===b||x.target===b).map(x=>x[k]))))]))}});return {by,means:Object.fromEntries(fields.map(k=>[k,avg(by.map(x=>x[k]))])),wins:Object.fromEntries(fields.map(k=>[k,by.filter(x=>x[k]>1e-12).length]))};}
   let a=calc(rows),deletes=fs.map(f=>calc(rows.filter(r=>r.ref!==f&&r.target!==f)).means);
   return {rows:rows.length,forestPairs:uniq(rows.map(r=>[r.target,r.ref].sort().join("|"))).length,forests:fs.length,...a,deleteRanges:Object.fromEntries(fields.map(k=>{let x=deletes.map(r=>r[k]).filter(x=>x!==null);return [k,x.length?[Math.min(...x),Math.max(...x)]:null]}))};
 }
 function armSummary(rows,models){
   let z={};
   for(const m of models){let rr=rows.filter(r=>r.models[m]);z[m]=meanForest(rr.map(r=>({target:r.target,ref:r.ref,...r.models[m].loss})),["CE","Hellinger","Wcomp","TVerr","Werr"]);let bb=rr.filter(r=>r.models[m].loss.Berr!==null);z[m].B=meanForest(bb.map(r=>({target:r.target,ref:r.ref,Berr:r.models[m].loss.Berr,predB:r.models[m].B,observedB:r.obs.B})),["Berr","predB","observedB"]);}
   let comp={};let cm=[["U","G"],["R","G"],["S","G"],["U","T"],["G","T"],["S","T"],["U","GT"],["G","GT"],["T","GT"],["S","GT"],["R","GT"],["N","G"],["N","GT"]];
   for(let [a,b] of cm){if(!models.includes(a)||!models.includes(b))continue;let rr=rows.filter(r=>r.models[a]&&r.models[b]);comp[a+"_"+b]=meanForest(rr.map(r=>({target:r.target,ref:r.ref,...Object.fromEntries(["CE","Hellinger","Wcomp","TVerr","Werr"].map(k=>[k,r.models[a].loss[k]-r.models[b].loss[k]]))})),["CE","Hellinger","Wcomp","TVerr","Werr"]);}
   // Every non-reference model's B loss evaluated on the exact same defined rows, and on a shared donor scalar.
   let base=models.filter(m=>m!=="R"&&m!=="N"),bb=rows.filter(r=>r.obs.B!==null&&r.scalarB!==null&&base.every(m=>r.models[m]&&r.models[m].loss.Berr!==null));
   let Bcomp={};
   for(let m of base){Bcomp["scalar_"+m]=meanForest(bb.map(r=>({target:r.target,ref:r.ref,gain:Math.abs(r.scalarB-r.obs.B)-r.models[m].loss.Berr,scalarError:Math.abs(r.scalarB-r.obs.B),modelError:r.models[m].loss.Berr,predB:r.models[m].B,observedB:r.obs.B})),["gain","scalarError","modelError","predB","observedB"]);}
   for(let [a,b] of cm){if(!base.includes(a)||!base.includes(b))continue;Bcomp[a+"_"+b]=meanForest(bb.map(r=>({target:r.target,ref:r.ref,gain:r.models[a].loss.Berr-r.models[b].loss.Berr})),["gain"]);}
   return {models:z,comp,Bcomp};
 }
 for(let [name,complete,minN,minSp,minV] of specifications){
   let pp=panels.map(p=>({...p,rows:p.rows.filter(r=>r.n>=minN&&tm.get(r.s).v>=minV&&(!complete||dm.has(r.s)))}));
   let pairs=[];
   for(let i=0;i<pp.length;i++)for(let j=i+1;j<pp.length;j++){
     let a=pp[i],b=pp[j];if(a.forest===b.forest)continue;
     let sp=a.rows.filter(r=>b.rows.some(s=>s.s===r.s)).map(r=>r.s).sort();
     if(sp.length<minSp||uniq(sp.map(gen)).length<2)continue;
     let pa=sp.map(s=>a.rows.find(r=>r.s===s)),pb=sp.map(s=>b.rows.find(r=>r.s===s));
     if(!["L","U"].every(h=>pLayer(pa,h)&&pLayer(pb,h)))continue;
     let C=matrix(sp).J,id=[a.key,b.key,sp.join(","),"rate"].join("::"),per=perms(sp,false,id);
     let obs={};
     for(const h of ["L","U"]){let k=id+"::"+h;if(!priorCache.has(k))priorCache.set(k,buff(pLayer(pa,h),pLayer(pb,h),C,per));obs[h]=priorCache.get(k);}
     pairs.push({a,b,sp,pa,pb,C,per,obs,id});
   }
   support.push({name,scope:complete?"diet":"all",pairs:pairs.length,forestPairs:uniq(pairs.map(r=>[r.a.forest,r.b.forest].sort().join("|"))).length,forests:uniq(pairs.flatMap(r=>[r.a.forest,r.b.forest])).length,taxa:uniq(pairs.flatMap(r=>r.sp)).length});
   let modelList=complete?["U","R","N","S","G","T","GT"]:["U","R","N","S","G"];
   let scalar=new Map;
   for(const h of ["L","U"]){
     for(const held of uniq(pp.map(r=>r.forest))){
       let z=pairs.filter(r=>r.a.forest!==held&&r.b.forest!==held&&r.obs[h].B!==null).map(r=>({target:r.b.forest,ref:r.a.forest,B:r.obs[h].B}));let s=meanForest(z,["B"],"incident");scalar.set(held+"|"+h,{value:s.forests>=5&&s.forestPairs>=5?s.means.B:null,n:s.forestPairs,forests:s.forests});
     }
   }
   for(let lam of [.01,.1,.001]){
     let rows=[];
     for(let pair of pairs)for(let rev of [false,true]){
       let A=rev?pair.b:pair.a,B=rev?pair.a:pair.b,aa=rev?pair.pb:pair.pa,bb=rev?pair.pa:pair.pb,sp=pair.sp,C=pair.C;
       for(let h of ["L","U"]){
         const x=pLayer(aa,h),y=pLayer(bb,h),n=sp.length,base=pair.obs[h],s=scalar.get(B.forest+"|"+h);
         const fitted={};for(let m of modelList.filter(m=>!["U","R","N"].includes(m))){let z=train(name,pp,B.forest,h,m,lam);if(z){let v=z.predict(sp);fitted[m]={...v,fit:z.key}}}
         if(Object.keys(fitted).length!==modelList.filter(m=>!["U","R","N"].includes(m)).length){info.fitStops++;continue;}
         const donors=pp.filter(p=>p.forest!==B.forest&&sp.every(s=>p.rows.some(r=>r.s===s))).map(p=>({f:p.forest,p:pLayer(sp.map(s=>p.rows.find(r=>r.s===s)),h)})).filter(p=>p.p);
         if(donors.some(p=>p.f===B.forest))throw Error("donor leakage");info.leakageChecks+=donors.length;
         let dfs=uniq(donors.map(r=>r.f)),N=dfs.length>=2?sp.map((_,i)=>avg(dfs.map(f=>avg(donors.filter(r=>r.f===f).map(r=>r.p[i]))))):null;
         let all={U:{p:Array(n).fill(1/n),unsupported:[]},R:{p:x,unsupported:[]},...fitted};if(N)all.N={p:N,unsupported:[]};
         let models={};
         for(let [m,v] of Object.entries(all)){
           ck(sum(v.p),1);if(v.p.some(x=>x<0))throw Error("invalid probability");
           let p=v.p,CE=-sum(y.map((z,i)=>z*Math.log((1-1e-6)*p[i]+1e-6/n))),Hellinger=.5*sum(y.map((z,i)=>(Math.sqrt(z)-Math.sqrt(p[i]))**2));
           let Wcomp=cost(p,y,C).W;
           let pred=buff(x,p,C,pair.per);
           models[m]={p,unsupported:v.unsupported,fit:v.fit||null,...pred,loss:{CE,Hellinger,Wcomp,TVerr:Math.abs(pred.tv-base.tv),Werr:Math.abs(pred.W-base.W),Berr:pred.B===null||base.B===null?null:Math.abs(pred.B-base.B)}};
         }
         // Strong common-roster scalar is undefined if <2 independent donor forest pairs containing every taxon.
         let z=[];
         if(dfs.length>=3){for(let i=0;i<donors.length;i++)for(let j=i+1;j<donors.length;j++){let a=donors[i],b=donors[j];if(a.f===b.f)continue;let q=buff(a.p,b.p,C,pair.per);if(q.B!==null)z.push({target:b.f,ref:a.f,B:q.B});}}
         let strong=meanForest(z,["B"],"incident"),strongScalar=strong.forestPairs>=2?strong.means.B:null;
         rows.push({arm:name,lambda:lam,id:pair.id,ref:A.forest,target:B.forest,refPanel:A.key,targetPanel:B.key,sp,h,obs:base,refP:x,targetP:y,models,scalarB:s.value,scalarSupport:s.n,scalarForests:s.forests,donorForests:dfs,strongScalar,strongSupport:strong.forestPairs});
       }
     }
     let by={};for(let h of ["L","U"]){let z=rows.filter(r=>r.h===h);by[h]=armSummary(z,modelList);let ms=modelList.filter(m=>m!=="R"&&m!=="N");let a=z.filter(r=>r.strongScalar!==null&&r.obs.B!==null&&ms.every(m=>r.models[m].loss.Berr!==null));by[h].strongScalar={};for(let m of ms)by[h].strongScalar[m]=meanForest(a.map(r=>({target:r.target,ref:r.ref,gain:Math.abs(r.strongScalar-r.obs.B)-r.models[m].loss.Berr,scalarError:Math.abs(r.strongScalar-r.obs.B),modelError:r.models[m].loss.Berr})),["gain","scalarError","modelError"]);}
     arms.push({name,lambda:lam,nRows:rows.length,modelList,by});predictions.push(...rows);
   }
 }
 const fitRecords=[...fcache.values()].map(({feature,predict,...r})=>r);
 return {support,diet:[...dm],solver:audit,audit:info,arms,predictions,fits:fitRecords};
}
if(require.main===module){const fs=require("fs");console.log(JSON.stringify(run(...process.argv.slice(2).map(x=>fs.readFileSync(x,"utf8")))));}
module.exports=run;
