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
 const cache=new Map,all=[];
 function calculate(a,b,sp,weight){
   let id=[a.key,b.key,sp.join(","),weight].join("::");if(cache.has(id))return cache.get(id);
   let x=sp.map(s=>a.rows.find(r=>r.s===s)),y=sp.map(s=>b.rows.find(r=>r.s===s)),mat=matrix(sp);let layers={};let deltas={};
   for(let layer of ["U","L"]){function prob(v){let z=v.map(r=>weight==="equal"?(layer==="U"?r.q:1-r.q):(layer==="U"?r.h/r.e:r.l));let k=sum(z);return k>0?z.map(w=>w/k):null}
    let pa=prob(x),pb=prob(y);if(!pa||!pb){let rr={id,stop:"empty layer"};cache.set(id,rr);return rr}let d=pa.map((v,i)=>pb[i]-v),tv=sum(d.filter(v=>v>0));check(sum(d),0);if(tv<=1e-10){let rr={id,stop:"zero TV"};cache.set(id,rr);return rr}layers[layer]={pa,pb,tv,observed:{},nulls:{}};deltas[layer]=d;
    for(let m of ["D","A","J"]){let z=transport(d,mat[m],true);layers[layer].observed[m]=z.cost;if(m==="J"){layers[layer].jointFlow=z.flow;layers[layer].jointComponents={D:sum(z.flow.map(([i,j,w])=>w*mat.D[i][j])),A:sum(z.flow.map(([i,j,w])=>w*mat.A[i][j]))}}if(audit.bruteChecks<90){let v=transport(d,mat[m],false,true);audit.bruteChecks++;audit.maxBruteGap=Math.max(audit.maxBruteGap,Math.abs(v.cost-z.cost));if(Math.abs(v.cost-z.cost)>1e-8)throw Error("BF compare")}}
   }
   let nulls={};for(let type of ["all","genus"]){let pp=perms(sp,type==="genus",id),v={};for(let layer of ["U","L"])v[layer]={D:[],A:[],J:[]};for(let perm of pp.p){for(let m of ["D","A","J"]){let C=perm.map(i=>perm.map(j=>mat[m][i][j]));for(let layer of ["U","L"])v[layer][m].push(transport(deltas[layer],C).cost)}}
    nulls[type]={exact:pp.exact,totalAssignments:pp.total,n:pp.p.length};for(let layer of ["U","L"]){layers[layer].nulls[type]={};for(let m of ["D","A","J"]){let a=v[layer][m],o=layers[layer].observed[m],mu=avg(a),mi=Math.min(...a),ma=Math.max(...a);layers[layer].nulls[type][m]={mean:mu,min:mi,max:ma,lowerRank:a.filter(x=>x<=o+1e-10).length/a.length,reduction:mu>1e-12?1-o/mu:null,informative:ma-mi>1e-10}}}
   }
   let rr={id,forestA:a.forest,forestB:b.forest,panelA:a.key,panelB:b.key,sp,weight,layers,nulls};cache.set(id,rr);return rr;
 }
 const specs=[["primary",5,5,1,"equal"],["count10",10,5,1,"equal"],["vouchers2",5,5,2,"equal"],["shared7",5,7,1,"equal"],["countWeighted",5,5,1,"rate"]];
 const arms=[];
 for(let [name,minN,minSp,minV,weight] of specs){for(let scope of ["different","same"]){let rows=[],stops=[];for(let i=0;i<panels.length;i++)for(let j=i+1;j<panels.length;j++){let a=panels[i],b=panels[j];if((a.forest===b.forest)!==(scope==="same"))continue;let sp=a.rows.filter(r=>r.n>=minN&&tm.get(r.s).v>=minV&&b.rows.some(s=>s.s===r.s&&s.n>=minN)).map(r=>r.s).sort();if(sp.length<minSp||uniq(sp.map(gen)).length<2){stops.push({a:a.key,b:b.key,n:sp.length,reason:"roster"});continue}let rr=calculate(a,b,sp,weight);if(rr.stop){stops.push({a:a.key,b:b.key,n:sp.length,reason:rr.stop});continue}rows.push(rr)}
   function summarize(type,m,layer){let z=rows.map(r=>{let ls=layer==="both"?["U","L"]:[layer],v=ls.map(l=>r.layers[l].nulls[type][m]);if(v.some(x=>x.reduction===null)||(type==="genus"&&!v.every(x=>x.informative)))return null;return {a:r.forestA,b:r.forestB,value:avg(v.map(x=>x.reduction)),obs:avg(ls.map(l=>r.layers[l].observed[m])),ref:avg(v.map(x=>x.mean)),tv:avg(ls.map(l=>r.layers[l].tv))}}).filter(Boolean);let keys=uniq(z.map(r=>[r.a,r.b].sort().join("|"))),fp=keys.map(k=>{let a=z.filter(r=>[r.a,r.b].sort().join("|")===k);return {key:k,a:a[0].a,b:a[0].b,n:a.length,...Object.fromEntries(["value","obs","ref","tv"].map(k=>[k,avg(a.map(r=>r[k]))]))}});let forests=uniq(fp.flatMap(r=>[r.a,r.b]));function aggregate(fp){let fs=uniq(fp.flatMap(r=>[r.a,r.b]));let by=fs.map(f=>({forest:f,value:avg(fp.filter(r=>r.a===f||r.b===f).map(r=>r.value)),obs:avg(fp.filter(r=>r.a===f||r.b===f).map(r=>r.obs)),ref:avg(fp.filter(r=>r.a===f||r.b===f).map(r=>r.ref)),tv:avg(fp.filter(r=>r.a===f||r.b===f).map(r=>r.tv))}));return {by,mean:avg(by.map(r=>r.value)),obs:avg(by.map(r=>r.obs)),ref:avg(by.map(r=>r.ref)),tv:avg(by.map(r=>r.tv)),wins:by.filter(r=>r.value>0).length}}
   let a=aggregate(fp),del=forests.map(f=>aggregate(fp.filter(r=>r.a!==f&&r.b!==f)).mean).filter(x=>x!==null);return {rows:z.length,forestPairs:fp.length,forests:forests.length,...a,deleteRange:del.length?[Math.min(...del),Math.max(...del)]:null,forestPairRows:fp};}
   let stats={};for(let type of ["all","genus"]){stats[type]={};for(let m of ["D","A","J"]){stats[type][m]={};for(let layer of ["U","L","both"])stats[type][m][layer]=summarize(type,m,layer)}}
   arms.push({name,scope,weight,rows:rows.length,forests:uniq(rows.flatMap(r=>[r.forestA,r.forestB])).length,forestPairs:uniq(rows.map(r=>[r.forestA,r.forestB].sort().join("|"))).length,stops,ids:rows.map(r=>r.id),stats});}
 }
 return {scale:scales,roster:t,panels:panels.map(p=>({key:p.key,n:p.rows.length})),audit,arms,ledger:[...cache.values()]};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(run(...process.argv.slice(2).map(x=>fs.readFileSync(x,'utf8')))));}
module.exports=run;
