function run(traitText,fieldText,dietText,priorText){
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
 const dc=["det_inv","det_vend","det_vect","det_vfish","det_vunk","det_scav","det_fruit","det_nect","det_seed","det_plantother"];
 const diets=new Map(),dietAudit=[];
 for(const r of csv(dietText)){if(!tm.has(r.species))continue;if(diets.has(r.species))throw Error("duplicate diet");
 const a=dc.map(k=>r[k]===""?NaN:+r[k]);if(r.flag!=="False"||!a.every(x=>Number.isFinite(x)&&x>=0)||Math.abs(sum(a)-100)>1e-6){dietAudit.push({species:r.species,status:"incomplete/flagged"});continue}
 const g=[["invertebrate",a[0]],["vertebrate",sum(a.slice(1,6))],["fruit",a[6]],["nectar",a[7]],["other_plant",a[8]+a[9]]],z=g.find(x=>x[1]>50);
 diets.set(r.species,z?z[0]:"mixed");dietAudit.push({species:r.species,status:"admitted",class:diets.get(r.species),components:a});
 }
 if(diets.size!==28)throw Error("diet support "+diets.size);
 const prior=JSON.parse(priorText),priorMap=new Map(prior.filter(r=>r.weight==="rate"&&!r.stop).map(r=>[r.id,r]));
 const modelAudit={fits:0,iterations:0,maxGradient:0,maxIndependentPredictionDifference:0,maxIndependentGradient:0,independentFits:0,leakageChecks:0,priorEndpointChecks:0,maxPriorError:0,zeroObservedTV:0,zeroPredictedTV:0,undefinedNull:0};
 function softmax(a){let m=Math.max(...a),z=a.map(x=>Math.exp(x-m)),s=sum(z);return z.map(x=>x/s)}
 function dot(a,b){return sum(a.map((v,i)=>v*b[i]))}
 function linSolve(A,b){
   let n=b.length,M=A.map((r,i)=>r.slice().concat(b[i]));
   for(let k=0;k<n;k++){let j=k;for(let i=k+1;i<n;i++)if(Math.abs(M[i][k])>Math.abs(M[j][k]))j=i;[M[j],M[k]]=[M[k],M[j]];if(Math.abs(M[k][k])<1e-13)throw Error("singular");
   for(let i=k+1;i<n;i++){let a=M[i][k]/M[k][k];for(let c=k;c<=n;c++)M[i][c]-=a*M[k][c];}}
   let x=Array(n).fill(0);for(let i=n-1;i>=0;i--){let v=M[i][n];for(let j=i+1;j<n;j++)v-=M[i][j]*x[j];x[i]=v/M[i][i]}return x;
 }
 const blocks={N:[],D:["d"],G:["g"],GD:["g","d"],S:["s"],SGD:["s","g","d"],SG:["s","g"]};
 function label(s,k){return k+":"+(k==="g"?gen(s):k==="s"?s:diets.get(s))}
 function features(sp,model){return sp.map(s=>blocks[model].map(k=>label(s,k)))}
 function normalized(a){let k=sum(a);return k>0?a.map(x=>x/k):null}
 function layerProb(rows,h){return normalized(rows.map(r=>h==="U"?r.h/r.e:r.l))}
 function ce(y,p){return -sum(y.map((v,i)=>v*Math.log(Math.max(1e-300,p[i]))))}
 function fit(train,model,h,lambda){
   const fs=uniq(train.map(p=>p.forest)),raw=train.map(p=>({forest:p.forest,sp:p.rows.map(r=>r.s),y:layerProb(p.rows,h)})).filter(p=>p.y&&p.sp.length>=2),f0=uniq(raw.map(r=>r.forest));
   if(f0.length<5||raw.length<5)return null;
   const terms=uniq(raw.flatMap(p=>features(p.sp,model).flat())).sort(),n=terms.length,idx=new Map(terms.map((s,i)=>[s,i]));
   const z=raw.map(p=>({y:p.y,X:features(p.sp,model).map(a=>a.map(k=>idx.get(k))),w:1/f0.length/raw.filter(r=>r.forest===p.forest).length}));
   check(sum(z.map(r=>r.w)),1);
   function objective(b,wantH){
     let loss=lambda*dot(b,b)/2,g=b.map(v=>lambda*v),H=wantH?Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?lambda:0)):null;
     for(const r of z){let p=softmax(r.X.map(k=>sum(k.map(i=>b[i]))));loss+=r.w*ce(r.y,p);let m=Array(n).fill(0);
       for(let j=0;j<p.length;j++){for(let i of r.X[j]){g[i]+=r.w*(p[j]-r.y[j]);if(wantH)m[i]+=p[j]}
       if(wantH)for(let i of r.X[j])for(let k of r.X[j])H[i][k]+=r.w*p[j];}
       if(wantH)for(let i=0;i<n;i++)if(m[i])for(let k=0;k<n;k++)if(m[k])H[i][k]-=r.w*m[i]*m[k];
     }return {loss,g,H};
   }
   let b=Array(n).fill(0),it=0;
   for(;it<100&&n;it++){let a=objective(b,true);if(Math.max(...a.g.map(Math.abs))<=1e-9)break;let d=linSolve(a.H,a.g.map(x=>-x)),alpha=1;
   while(alpha>1e-12&&objective(b.map((v,i)=>v+alpha*d[i]),false).loss>a.loss+1e-4*alpha*dot(a.g,d)+1e-15)alpha/=2;if(alpha<=1e-12)throw Error("line search");b=b.map((v,i)=>v+alpha*d[i]);}
   let g=objective(b,false),maxg=Math.max(0,...g.g.map(Math.abs));if(maxg>1e-7)throw Error("gradient "+maxg);
   modelAudit.fits++;modelAudit.iterations+=it;modelAudit.maxGradient=Math.max(modelAudit.maxGradient,maxg);
   // Separate gradient-only replay, deterministic subset of fits (no Hessian).
   if(n&&modelAudit.independentFits<18){let c=Array(n).fill(0),gg;for(let k=0;k<10000;k++){gg=objective(c,false);if(Math.max(...gg.g.map(Math.abs))<1e-9)break;
     // With at most 3 one-hot features per row, Lipschitz <= 3 + lambda.
     c=c.map((v,i)=>v-gg.g[i]/(3+lambda));
   }gg=objective(c,false);let e=Math.max(...gg.g.map(Math.abs));if(e>1e-7)throw Error("gradient replay");
   let ep=0;for(const r of z){let u=softmax(r.X.map(k=>sum(k.map(i=>b[i])))),v=softmax(r.X.map(k=>sum(k.map(i=>c[i]))));ep=Math.max(ep,...u.map((x,i)=>Math.abs(x-v[i])))}
   if(ep>1e-6)throw Error("independent prediction disagreement "+ep);modelAudit.independentFits++;modelAudit.maxIndependentPredictionDifference=Math.max(modelAudit.maxIndependentPredictionDifference,ep);modelAudit.maxIndependentGradient=Math.max(modelAudit.maxIndependentGradient,e);}
   return {terms,b,loss:g.loss,maxGradient:maxg,iterations:it,forests:f0.length,panels:raw.length,trainForests:f0.sort(),predict(sp){let feat=features(sp,model);return {p:softmax(feat.map(x=>sum(x.map(k=>idx.has(k)?b[idx.get(k)]:0)))),novel:uniq(feat.flat().filter(k=>!idx.has(k))).sort()}}};
 }
 const dist=(a,b)=>sum(a.map((v,i)=>Math.abs(v-b[i])))/2;
 function absolute(a,b,C){const d=a.map((v,i)=>b[i]-v),T=dist(a,b);if(T<=1e-10)return 0;let v=transport(d,C);check(T,v.tv);return v.cost*T}
 function bmetric(a,b,C,pp){
   const T=dist(a,b);if(T<=1e-10)return {tv:T,w:0,b:null,mean:0,status:"zero TV"};
   let w=absolute(a,b,C),v=pp.p.map(p=>absolute(a,b,p.map(i=>p.map(j=>C[i][j])))),mu=avg(v);
   if(mu<=1e-12*T)return {tv:T,w,b:null,mean:mu,status:"zero null"};
   return {tv:T,w,b:1-w/mu,mean:mu,status:"ok"};
 }
 function aggTarget(rows,fields,pair=false){
   const forests=uniq(rows.map(r=>r.targetForest));
   function get(rr){let fs=uniq(rr.map(r=>r.targetForest));return fs.map(f=>{let a=rr.filter(r=>r.targetForest===f),refs=pair?uniq(a.map(r=>r.referenceForest)):["all"];
     return {forest:f,...Object.fromEntries(fields.map(k=>[k,avg(refs.map(s=>avg(a.filter(r=>!pair||r.referenceForest===s).map(r=>r[k]))))]))}})}
   let by=get(rows),means=Object.fromEntries(fields.map(k=>[k,avg(by.map(r=>r[k]))]));
   let del=forests.map(f=>get(rows.filter(r=>r.targetForest!==f&&(!pair||r.referenceForest!==f))));
   return {rows:rows.length,forests:by.length,means,by,positive:Object.fromEntries(fields.map(k=>[k,by.filter(x=>x[k]>1e-12).length])),deleteRange:Object.fromEntries(fields.map(k=>{let z=del.filter(x=>x.length).map(a=>avg(a.map(r=>r[k])));return [k,z.length?[Math.min(...z),Math.max(...z)]:null]}))};
 }
 function donorMean(rows,held){
   const a=rows.filter(r=>r.a!==held&&r.b!==held&&r.obs.b!==null),fp=uniq(a.map(r=>[r.a,r.b].sort().join("|"))).map(k=>{let x=a.filter(r=>[r.a,r.b].sort().join("|")===k);return {a:x[0].a,b:x[0].b,buff:avg(x.map(r=>r.obs.b))}});
   const fs=uniq(fp.flatMap(r=>[r.a,r.b]));
   return {n:a.length,pairs:fp.length,forests:fs.length,b:a.length>=5&&fs.length>=4?avg(fs.map(f=>avg(fp.filter(r=>r.a===f||r.b===f).map(r=>r.buff)))):null};
 }
 function compare(rows,models,metrics,pair=false){let fields=models.flatMap(m=>metrics.map(k=>m+"_"+k));let a=rows.map(r=>({targetForest:r.targetForest,referenceForest:r.referenceForest,...Object.fromEntries(fields.map(k=>{let i=k.indexOf("_"),m=k.slice(0,i),v=k.slice(i+1);return [k,r.loss[m][v]]}))}));let scores=aggTarget(a,fields,pair);
   let cs=[];for(let m of models)for(let base of models){if(m===base)continue;let v=metrics.map(k=>({metric:k,...aggTarget(a.map(r=>({targetForest:r.targetForest,referenceForest:r.referenceForest,gain:r[base+"_"+k]-r[m+"_"+k]})),["gain"],pair)}));cs.push({model:m,base,metrics:v.map(x=>({metric:x.metric,meanGain:x.means.gain,wins:x.positive.gain,deleteRange:x.deleteRange.gain,relativeGain:scores.means[base+"_"+x.metric]>1e-12?x.means.gain/scores.means[base+"_"+x.metric]:null}))})}
   return {scores,contrasts:cs};
 }
 const specs=[["primary",true,5,5,1,.05],["count10",true,10,5,1,.05],["vouchers2",true,5,5,2,.05],["shared7",true,5,7,1,.05],["lambda01",true,5,5,1,.01],["lambda20",true,5,5,1,.20],["full36",false,5,5,1,.05]];
 const arms=[],fitLedger=[],targetLedger=[],pairLedger=[],observedCache=new Map();
 for(const [name,useDiet,minN,minSp,minV,lambda] of specs){
   const models=useDiet?["N","D","G","GD","S","SGD"]:["N","G","S","SG"],selected=panels.map(p=>({...p,rows:p.rows.filter(r=>r.n>=minN&&tm.get(r.s).v>=minV&&(!useDiet||diets.has(r.s)))})).filter(p=>p.rows.length>=2);
   const targets=selected.filter(p=>p.rows.length>=minSp&&uniq(p.rows.map(r=>gen(r.s))).length>=2);
   const fs=uniq(targets.map(r=>r.forest)),byLayer={U:[],L:[]},fits=new Map(),stops=[];
   for(const h of ["U","L"])for(const forest of fs){
     const tr=selected.filter(p=>p.forest!==forest);if(tr.some(r=>r.forest===forest))throw Error("leakage");modelAudit.leakageChecks+=tr.length;
     for(const m of models){let f=fit(tr,m,h,lambda);if(f){if(f.trainForests.includes(forest))throw Error("leak");fits.set([h,forest,m].join("|"),f);let {predict,...rest}=f;fitLedger.push({arm:name,layer:h,held:forest,model:m,...rest});}}
     for(const p of targets.filter(p=>p.forest===forest)){
       const sp=p.rows.map(r=>r.s),y=layerProb(p.rows,h),C=matrix(sp);
       if(!y||models.some(m=>!fits.has([h,forest,m].join("|")))){stops.push({layer:h,panel:p.key,reason:"empty layer or training support"});continue}
       let pred={},loss={};for(const m of models){let z=fits.get([h,forest,m].join("|")).predict(sp);pred[m]=z;loss[m]={ce:ce(y,z.p),tv:dist(y,z.p),WJ:absolute(y,z.p,C.J),WD:absolute(y,z.p,C.D),WA:absolute(y,z.p,C.A)};check(sum(z.p),1);}
       let row={arm:name,layer:h,panel:p.key,targetForest:p.forest,sp,y,pred,loss};byLayer[h].push(row);targetLedger.push(row);
     }
   }
   let observed={U:[],L:[]},pairs=[];
   for(let i=0;i<targets.length;i++)for(let j=i+1;j<targets.length;j++){
     let a=targets[i],b=targets[j];if(a.forest===b.forest)continue;
     let sp=a.rows.filter(r=>b.rows.some(s=>s.s===r.s)).map(r=>r.s).sort();if(sp.length<minSp||uniq(sp.map(gen)).length<2)continue;
     let id=[a.key,b.key,sp.join(","),"rate"].join("::"),C=matrix(sp),pp=perms(sp,false,id),v=observedCache.get(id);
     if(!v){v={};for(const h of ["U","L"]){
       let pa=layerProb(sp.map(s=>a.rows.find(r=>r.s===s)),h),pb=layerProb(sp.map(s=>b.rows.find(r=>r.s===s)),h);
       if(!pa||!pb){v[h]={status:"empty layer"};continue}
       let obs=bmetric(pa,pb,C.J,pp);if(obs.status==="zero TV")modelAudit.zeroObservedTV++;
       v[h]={pa,pb,obs,status:obs.status};
       let old=priorMap.get(id);if(old){let x=old.layers[h];for(const [u,w] of [[obs.tv,x.tv],[obs.w/obs.tv,x.observed.J],[obs.mean/obs.tv,x.nulls.all.J.mean],[obs.b,x.nulls.all.J.reduction]]){let e=Math.abs(u-w);if(!Number.isFinite(e)||e>1e-8)throw Error("prior endpoint "+e);modelAudit.priorEndpointChecks++;modelAudit.maxPriorError=Math.max(modelAudit.maxPriorError,e);}}
     }observedCache.set(id,v)}
     pairs.push({a,b,sp,id,C,pp,v});
     for(const h of ["U","L"])if(v[h].status==="ok")observed[h].push({id,a:a.forest,b:b.forest,obs:v[h].obs});
   }
   let functional={U:[],L:[]},pairStops=[];
   for(const {a,b,sp,id,C,pp,v} of pairs)for(const h of ["U","L"]){
     if(v[h].status!=="ok"){pairStops.push({id,layer:h,reason:v[h].status});continue}
     const actual=v[h].obs;
     for(const reverse of [false,true]){
       let target=reverse?a:b,ref=reverse?b:a,pa=reverse?v[h].pb:v[h].pa,pb=reverse?v[h].pa:v[h].pb,hold=target.forest;
       let donor=donorMean(observed[h],hold);
       if(models.some(m=>!fits.has([h,hold,m].join("|")))){pairStops.push({id,layer:h,target:target.key,reason:"fit unavailable"});continue}
       let predictions={},loss={};
       for(const m of models){let z=fits.get([h,hold,m].join("|")).predict(sp),pred=bmetric(pa,z.p,C.J,pp);
         if(pred.status==="zero TV")modelAudit.zeroPredictedTV++;if(pred.status==="zero null")modelAudit.undefinedNull++;
         predictions[m]={...pred,p:z.p,novel:z.novel};
         loss[m]={ce:ce(pb,z.p),tv:dist(pb,z.p),WJ:absolute(pb,z.p,C.J),diagTV:Math.abs(pred.tv-actual.tv),diagW:Math.abs(pred.w-actual.w),buffer:pred.b===null?null:Math.abs(pred.b-actual.b)};
       }
       loss.B0={buffer:donor.b===null?null:Math.abs(donor.b-actual.b)};loss.B1={buffer:Math.abs(actual.b)};
       let row={arm:name,layer:h,id,target:target.key,reference:ref.key,targetForest:hold,referenceForest:ref.forest,sp,pa,pb,actual,donor,predictions,loss};
       pairLedger.push(row);functional[h].push(row);
     }
   }
   let stats={};for(const h of ["U","L"]){
     let z=functional[h],ok=z.filter(r=>[...models,"B0","B1"].every(m=>r.loss[m].buffer!==null)),comp=compare(byLayer[h],models,["ce","tv","WJ","WD","WA"]),pairComp=compare(z,models,["ce","tv","WJ","diagTV","diagW"],true),buffer=compare(ok,[...models,"B0","B1"],["buffer"],true);
     stats[h]={composition:comp,pairComposition:pairComp,buffer,observedPairs:observed[h].length,eligibleOrdered:z.length,commonBufferRows:ok.length,bufferMissing:z.length-ok.length,missingByModel:Object.fromEntries([...models,"B0","B1"].map(m=>[m,z.filter(r=>r.loss[m].buffer===null).length])),targetNovelty:Object.fromEntries(models.map(m=>[m,byLayer[h].filter(r=>r.pred[m].novel.length>0).length]))};
   }
   arms.push({name,useDiet,minN,minSp,minV,lambda,models,trainPanels:selected.length,targets:targets.map(p=>({panel:p.key,n:p.rows.length,forest:p.forest})),taxa:uniq(targets.flatMap(p=>p.rows.map(r=>r.s))).length,stops,pairStops,stats});
 }
 return {scale:scales,dietAudit,dietRoster:[...diets.entries()],audit,modelAudit,arms,fitLedger,targetLedger,pairLedger};
}
if(require.main===module){const fs=require("fs");console.log(JSON.stringify(run(...process.argv.slice(2).map(x=>fs.readFileSync(x,"utf8")))));}
module.exports=run;
