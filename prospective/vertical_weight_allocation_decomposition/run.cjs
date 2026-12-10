function run(traitText,fieldText){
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
 const cache=new Map();
 const keys=["d","w0","w1","q0","q1"],domains=["D","A","J"];
 const extra={zeroEdges:0,triangleChecks:0,maxTriangleViolation:0,identityChecks:0,maxIdentityError:0,priorEndpointChecks:0,maxPriorEndpointError:0};
 function identity(a,b,tol=1e-9){let e=Math.abs(a-b);if(!Number.isFinite(e)||e>tol)throw Error("identity "+a+" "+b);extra.identityChecks++;extra.maxIdentityError=Math.max(extra.maxIdentityError,e)}
 function tri(a,b){let e=Math.max(0,b-a);extra.triangleChecks++;extra.maxTriangleViolation=Math.max(extra.maxTriangleViolation,e);if(e>1e-8)throw Error("triangle "+e)}
 function terms(v){let W=(v.w0+v.w1)/2,Q=(v.q0+v.q1)/2,S=W+Q-v.d,phiW=(v.d+W-Q)/2,phiQ=(v.d+Q-W)/2;
   tri(v.w0+v.q1,v.d);tri(v.q0+v.w1,v.d);tri(W+Q,v.d);identity(phiW+phiQ,v.d);identity(W+Q-S,v.d);
   // Average the two path-order Shapley attributions over both endpoint orientations.
   identity(phiW,((v.w0+v.d-v.q0)/2+(v.w1+v.d-v.q1)/2)/2);
   identity(phiQ,((v.q0+v.d-v.w0)/2+(v.q1+v.d-v.w1)/2)/2);
   return {...v,W,Q,S,phiW,phiQ,orderW:v.w1-v.w0,orderQ:v.q1-v.q0};
 }
 const delta=(a,b)=>b.map((v,i)=>v-a[i]);
 function tv(d){let a=sum(d.filter(v=>v>0));identity(sum(d),0);identity(a,sum(d.map(Math.abs))/2);return a}
 function distances(deltas,TV,C,replay=false){let v={};for(let k of keys){if(TV[k]<=1e-12){v[k]=0;extra.zeroEdges++;continue}let z=transport(deltas[k],C);v[k]=z.cost*TV[k];identity(z.tv,TV[k]);
   if(replay&&audit.bruteChecks<90){let zz=transport(deltas[k],C,false,true);audit.bruteChecks++;audit.maxBruteGap=Math.max(audit.maxBruteGap,Math.abs(zz.cost-z.cost));identity(z.cost,zz.cost);}
 }return terms(v)}
 function normalize(a){let s=sum(a);return s>0?a.map(x=>x/s):null}
 function calculate(a,b,sp){
   let id=[a.key,b.key,sp.join(","),"rate"].join("::");if(cache.has(id))return cache.get(id);
   let x=sp.map(s=>a.rows.find(r=>r.s===s)),y=sp.map(s=>b.rows.find(r=>r.s===s)),mat=matrix(sp);
   let wA=normalize(x.map(r=>r.l+r.h/r.e)),wB=normalize(y.map(r=>r.l+r.h/r.e)),qA=x.map(r=>r.q),qB=y.map(r=>r.q),layers={},de={};
   for(let h of ["U","L"]){
     const prob=(w,q)=>normalize(w.map((v,i)=>v*(h==="U"?q[i]:1-q[i])));
     let p={AA:prob(wA,qA),BA:prob(wB,qA),AB:prob(wA,qB),BB:prob(wB,qB)};
     if(Object.values(p).some(v=>!v)){let r={id,stop:"empty crossed layer"};cache.set(id,r);return r}
     const pa=normalize(x.map(r=>h==="U"?r.h/r.e:r.l)),pb=normalize(y.map(r=>h==="U"?r.h/r.e:r.l));
     for(let i=0;i<sp.length;i++){identity(p.AA[i],pa[i]);identity(p.BB[i],pb[i]);}
     let ds={d:delta(p.AA,p.BB),w0:delta(p.AA,p.BA),w1:delta(p.AB,p.BB),q0:delta(p.AA,p.AB),q1:delta(p.BA,p.BB)},TV=Object.fromEntries(keys.map(k=>[k,tv(ds[k])]));
     if(TV.d<=1e-10){let r={id,stop:"zero endpoint TV"};cache.set(id,r);return r}
     layers[h]={p,TV:terms(TV),observed:{},nulls:{}};de[h]=ds;
     for(let m of domains)layers[h].observed[m]=distances(ds,TV,mat[m],true);
   }
   let nulls={};
   for(let type of ["all","genus"]){
     let pp=perms(sp,type==="genus",id);nulls[type]={exact:pp.exact,totalAssignments:pp.total,n:pp.p.length};
     const z={U:{},L:{}};
     for(let h of ["U","L"])for(let m of domains)z[h][m]=[];
     for(let perm of pp.p)for(let m of domains){
       let C=perm.map(i=>perm.map(j=>mat[m][i][j]));
       for(let h of ["U","L"])z[h][m].push(distances(de[h],layers[h].TV,C));
     }
     for(let h of ["U","L"]){layers[h].nulls[type]={};for(let m of domains){
       let a=z[h][m],o=layers[h].observed[m],TV=layers[h].TV,
           mu=Object.fromEntries(Object.keys(o).map(k=>[k,avg(a.map(v=>v[k]))])),
           lo=Math.min(...a.map(v=>v.d/TV.d)),hi=Math.max(...a.map(v=>v.d/TV.d)),
           ref=mu.d,informative=hi-lo>1e-10;
       identity(mu.phiW+mu.phiQ,mu.d);identity(mu.W+mu.Q-mu.S,mu.d);
       let attribution=null,path=null,edge={};
       if(ref>1e-12*TV.d){
         let total=1-o.d/ref,w=(mu.phiW-o.phiW)/ref,q=(mu.phiQ-o.phiQ)/ref,
           pw=(mu.W-o.W)/ref,pq=(mu.Q-o.Q)/ref,ps=-(mu.S-o.S)/ref;
         identity(total,w+q);identity(total,pw+pq+ps);
         attribution={total,w,q,diff:w-q};path={w:pw,q:pq,slack:ps};
       }
       for(let k of ["w0","w1","q0","q1"]){edge[k]=TV[k]>1e-12?{tv:TV[k],obs:o[k]/TV[k],ref:mu[k]/TV[k],reduction:mu[k]>1e-12*TV[k]?1-o[k]/mu[k]:null}:null}
       layers[h].nulls[type][m]={mean:mu,min:lo,max:hi,informative,lowerRank:a.filter(v=>v.d/TV.d<=o.d/TV.d+1e-10).length/a.length,attribution,path,edge};
     }}
   }
   let r={id,forestA:a.forest,forestB:b.forest,panelA:a.key,panelB:b.key,sp,wA,wB,qA,qB,layers,nulls};cache.set(id,r);return r;
 }
 const specs=[["primary",5,5,1],["count10",10,5,1],["vouchers2",5,5,2],["shared7",5,7,1]],arms=[];
 function aggregate(z,fields){
   let fp=uniq(z.map(r=>[r.a,r.b].sort().join("|"))).map(key=>{let a=z.filter(r=>[r.a,r.b].sort().join("|")===key);return {key,a:a[0].a,b:a[0].b,n:a.length,...Object.fromEntries(fields.map(k=>[k,avg(a.map(r=>r[k]))]))}});
   function get(fp){let fs=uniq(fp.flatMap(r=>[r.a,r.b])),by=fs.map(f=>{let a=fp.filter(r=>r.a===f||r.b===f);return {forest:f,...Object.fromEntries(fields.map(k=>[k,avg(a.map(r=>r[k]))]))}});return {by,means:Object.fromEntries(fields.map(k=>[k,avg(by.map(r=>r[k]))])),wins:Object.fromEntries(fields.map(k=>[k,by.filter(r=>r[k]>1e-12).length]))}}
   let a=get(fp),deletes=a.by.map(r=>get(fp.filter(p=>p.a!==r.forest&&p.b!==r.forest)).means);
   return {rows:z.length,forestPairs:fp.length,forests:a.by.length,...a,deleteRanges:Object.fromEntries(fields.map(k=>{let a=deletes.map(r=>r[k]).filter(v=>v!==null);return [k,a.length?[Math.min(...a),Math.max(...a)]:null]})),forestPairRows:fp};
 }
 function summarize(rows,type,m,h){
   let hs=h==="both"?["U","L"]:[h],fields=["total","w","q","diff","pathW","pathQ","pathSlack","obs","ref","tv","tvW","tvQ","tvSlack","tvPhiW","tvPhiQ","obsW","obsQ","obsSlack","refW","refQ","refSlack","obsOrderW","obsOrderQ"];
   let z=[];
   for(let r of rows){
     let vv=hs.map(h=>r.layers[h]);if(vv.some(v=>!v.nulls[type][m].attribution||(type==="genus"&&!v.nulls[type][m].informative)))continue;
     let q=vv.map(v=>{let n=v.nulls[type][m],o=v.observed[m],t=v.TV;return {...n.attribution,pathW:n.path.w,pathQ:n.path.q,pathSlack:n.path.slack,obs:o.d/t.d,ref:n.mean.d/t.d,tv:t.d,tvW:t.W,tvQ:t.Q,tvSlack:t.S,tvPhiW:t.phiW,tvPhiQ:t.phiQ,obsW:o.W,obsQ:o.Q,obsSlack:o.S,refW:n.mean.W,refQ:n.mean.Q,refSlack:n.mean.S,obsOrderW:o.orderW,obsOrderQ:o.orderQ}});
     z.push({a:r.forestA,b:r.forestB,...Object.fromEntries(fields.map(k=>[k,avg(q.map(v=>v[k]))]))});
   }
   return aggregate(z,fields);
 }
 for(let [name,minN,minSp,minV] of specs)for(let scope of ["different","same"]){
   let rows=[],stops=[];
   for(let i=0;i<panels.length;i++)for(let j=i+1;j<panels.length;j++){
     let a=panels[i],b=panels[j];if((a.forest===b.forest)!==(scope==="same"))continue;
     let sp=a.rows.filter(r=>r.n>=minN&&tm.get(r.s).v>=minV&&b.rows.some(s=>s.s===r.s&&s.n>=minN)).map(r=>r.s).sort();
     if(sp.length<minSp||uniq(sp.map(gen)).length<2){stops.push({a:a.key,b:b.key,n:sp.length,reason:"roster"});continue}
     let r=calculate(a,b,sp);if(r.stop){stops.push({a:a.key,b:b.key,n:sp.length,reason:r.stop});continue}rows.push(r);
   }
   let stats={};for(let type of ["all","genus"]){stats[type]={};for(let m of domains){stats[type][m]={};for(let h of ["U","L","both"])stats[type][m][h]=summarize(rows,type,m,h)}}
   arms.push({name,scope,rows:rows.length,ids:rows.map(r=>r.id),stops,stats});
 }
 return {scale:scales,roster:t,panels:panels.map(p=>({key:p.key,n:p.rows.length})),audit,extra,arms,ledger:[...cache.values()]};
}
if(require.main===module){const fs=require("fs");console.log(JSON.stringify(run(...process.argv.slice(2).map(x=>fs.readFileSync(x,"utf8")))));}
module.exports=run;
