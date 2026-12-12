const {execFileSync}=require('child_process'),crypto=require('crypto');
const pins=[{"ref":"07bb56d4d199a843a252f882f5045f043d4a8add","path":"prospective/held_forest_configuration_spine/FD_ALIGNMENT_primary_LEDGER.json","blob":"313747d0f5b5bc6b33fb4e169a7993b35165b629"},{"ref":"07bb56d4d199a843a252f882f5045f043d4a8add","path":"prospective/held_forest_configuration_spine/FD_ALIGNMENT_count10_LEDGER.json","blob":"7e4076542bc38194dc0ae4fb7ad200ba8e155d2e"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","blob":"e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json","blob":"b55265000636c27c0385b86e3c3805ff57fc660c"}];
const run=function run(src){
 const B=1999, modes=["rate","raw","pseudo","cap30"], thresholds=[0,.005,.01,.02,.05],sum=a=>a.reduce((x,y)=>x+y,0),mean=a=>sum(a)/a.length,assert=(x,m)=>{if(!x)throw Error(m)};
 const audit={tables:0,margin_checks:0,original_observed_checks:0,original_reference_checks:0,max_original_error:0,max_normalization_error:0};
 const [head,...lines]=src[2].trim().split(/\r?\n/).map(s=>s.split(","));
 const rows=lines.map(l=>{assert(l.length===head.length,"csv shape");return Object.fromEntries(head.map((k,i)=>[k,l[i]]))});
 const idx=new Map(rows.filter(r=>r.method==="capture").map(r=>[[r.forest,r.condition,r.species].join("|"),r]));
 const T=JSON.parse(src[3]).full.scaled,lf=[0];
 function logfac(n){for(let i=lf.length;i<=n;i++)lf.push(lf[i-1]+Math.log(i));return lf[n]}
 function lc(n,k){return logfac(n)-logfac(k)-logfac(n-k)}
 function la(a,b){if(a===-Infinity)return b;if(b===-Infinity)return a;if(a<b)[a,b]=[b,a];return a+Math.log1p(Math.exp(b-a))}
 function seed(s){let x=2166136261;for(let c of s)x=Math.imul(x^c.charCodeAt(0),16777619);return(x>>>0)||1}
 function rng(s){return()=>{s^=s<<13;s^=s>>>17;s^=s<<5;return(s>>>0)/4294967296}}
 function sampler(na,nb,K,total){
  const n=na.length,lo=K.map((v,i)=>Math.max(0,v-nb[i])),hi=K.map((v,i)=>Math.min(na[i],v)),mx=hi.map((v,i)=>v-lo[i]),target=total-sum(lo);
  const w=hi.map((v,i)=>Array.from({length:v-lo[i]+1},(_,j)=>lc(na[i],j+lo[i])+lc(nb[i],K[i]-j-lo[i])));
  const dp=new Array(n+1);dp[n]=new Float64Array(1);
  for(let i=n-1;i>=0;i--){let p=dp[i+1],m=Math.min(target,p.length-1+mx[i]),d=new Float64Array(m+1);d.fill(-Infinity);for(let v=0;v<=m;v++){let a=-Infinity;for(let k=Math.max(0,v-(p.length-1));k<=Math.min(mx[i],v);k++)a=la(a,w[i][k]+p[v-k]);d[v]=a}dp[i]=d}
  assert(Number.isFinite(dp[0][target]),"normalizer");const cache=Array.from({length:n},()=>new Map);
  function state(i,r){if(cache[i].has(r))return cache[i].get(r);const p=dp[i+1],a=Math.max(0,r-(p.length-1)),b=Math.min(mx[i],r),cum=[];let t=0;for(let k=a;k<=b;k++){t+=Math.exp(w[i][k]+p[r-k]-dp[i][r]);cum.push(t)}audit.max_normalization_error=Math.max(audit.max_normalization_error,Math.abs(t-1));assert(Math.abs(t-1)<1e-8,"normalization");const s={a,cum,t};cache[i].set(r,s);return s}
  return {logZ:dp[0][target],draw(random){let r=target,out=[];for(let i=0;i<n;i++){const {a,cum,t}=state(i,r),u=random()*t;let j=0;while(j<cum.length-1&&u>=cum[j])j++;const k=a+j;out.push(k+lo[i]);r-=k}assert(r===0,"remaining margin");return out}};
 }
 function check(a,b,type){const e=Math.abs(a-b);audit.max_original_error=Math.max(audit.max_original_error,e);assert(e<1e-9,"replay mismatch "+type+" "+a+" "+b);audit[type]++}
 function traits(spp){return [[3,4],[1]].map(js=>{const X=spp.map(s=>js.map(j=>T[s][j])),mu=js.map((_,i)=>mean(X.map(x=>x[i]))),Z=X.map(x=>x.map((v,i)=>v-mu[i])),V=mean(Z.map(x=>sum(x.map(v=>v*v))));assert(V>1e-12,"trait variance");return {Z,V}})}
 function D(q,tr){const m=mean(q),den=m*(1-m);assert(den>1e-15,"empty layer");const F=tr.map(({Z,V})=>sum(Z[0].map((_,j)=>mean(q.map((v,i)=>(v-m)*Z[i][j]))**2))/V/den);return F[0]-F[1]}
 function q(n,h,e,mode){return n.map((v,i)=>{let a=h[i],b=v-a;if(mode==="cap30"){const k=Math.min(30,v)/v;a*=k;b*=k}if(mode==="pseudo"||mode==="cap30"){a+=.5;b+=.5}const u=a/(mode==="raw"?1:e[i]);return u/(b+u)})}
 function margin(a,b){return a*b<-1e-16?Math.min(Math.abs(a),Math.abs(b)):0}
 function pair(p){const {na,nb,ha,hb,K,total}=p.counts,spp=p.species,ts=traits(spp),S=sampler(na,nb,K,total);
   check(S.logZ,p.logZ,"original_observed_checks");
   const es=[p.a,p.b].map(panel=>spp.map(s=>{const r=idx.get(panel+"|"+s);assert(r&&+r.effort_ratio>0,"missing effort");return +r.effort_ratio}));
   const result={a:p.a,b:p.b,forest_pair:p.forest_pair,n:p.n,modes:{}};
   for(let m of modes){const a=D(q(na,ha,es[0],m),ts),b=D(q(nb,hb,es[1],m),ts);check(a,p.results[m].observed.a.F.contrast,"original_observed_checks");check(b,p.results[m].observed.b.F.contrast,"original_observed_checks");const v=margin(a,b);check(+(v>0),p.results[m].stat.dominance_switch,"original_observed_checks");result.modes[m]={D_a:a,D_b:b,obs_M:v,obs_thresholds:thresholds.map(t=>+(v>t)),null_M:0,null_thresholds:thresholds.map(()=>0)}}
   const random=rng(seed(p.a+"|"+p.b+"|"+spp.join(",")));
   for(let j=0;j<B;j++){const x=S.draw(random),y=K.map((v,i)=>v-x[i]);assert(sum(x)===total&&sum(y)===sum(hb),"panel margins");audit.margin_checks+=2;for(let i=0;i<x.length;i++){assert(x[i]>=0&&x[i]<=na[i]&&y[i]>=0&&y[i]<=nb[i]&&x[i]+y[i]===K[i],"species margins");audit.margin_checks+=3}audit.tables++;
     for(let m of modes){const a=D(q(na,x,es[0],m),ts),b=D(q(nb,y,es[1],m),ts),v=margin(a,b),r=result.modes[m];r.null_M+=v/B;thresholds.forEach((t,k)=>{if(v>t)r.null_thresholds[k]++})}
   }
   for(let m of modes){const r=result.modes[m];r.null_thresholds=r.null_thresholds.map(v=>v/B);check(r.null_thresholds[0],p.results[m].reference.dominance_switch.mean,"original_reference_checks");r.excess_M=r.obs_M-r.null_M}
   return result;
 }
 function summary(details){const groups=new Map;for(const r of details){if(!groups.has(r.forest_pair))groups.set(r.forest_pair,[]);groups.get(r.forest_pair).push(r)}
   const forests=[...new Set(details.flatMap(r=>[r.a.split("|")[0],r.b.split("|")[0]]))];
   const out={forests,condition_pairs:details.length,forest_pairs:groups.size,modes:{}};
   for(let m of modes){const fp=[...groups].map(([k,v])=>({pair:k,obs:mean(v.map(x=>x.modes[m].obs_M)),ref:mean(v.map(x=>x.modes[m].null_M)),obs_t:thresholds.map((_,i)=>mean(v.map(x=>x.modes[m].obs_thresholds[i]))),ref_t:thresholds.map((_,i)=>mean(v.map(x=>x.modes[m].null_thresholds[i])))}));const obs=mean(fp.map(x=>x.obs)),ref=mean(fp.map(x=>x.ref));
     out.modes[m]={observed_M:obs,reference_M:ref,excess_M:obs-ref,positive_pairs:fp.filter(x=>x.obs>x.ref).length,thresholds:thresholds.map((t,i)=>({t,observed:mean(fp.map(x=>x.obs_t[i])),reference:mean(fp.map(x=>x.ref_t[i]))})),forest_deletions:forests.map(f=>{const keep=fp.filter(x=>!x.pair.split("|").includes(f));return {forest:f,n:keep.length,excess:keep.length?mean(keep.map(x=>x.obs-x.ref)):null}}),pair_deletions:fp.map(x=>({pair:x.pair,excess:fp.length>1?mean(fp.filter(y=>x!==y).map(y=>y.obs-y.ref)):null})),forest_pair_detail:fp}
   }return out;
 }
 const results={};for(const [i,k] of [[0,"primary"],[1,"count10"]]){const p=JSON.parse(src[i]);assert(p.length===(i===0?12:2),"frozen support");const details=p.map(pair);results[k]={summary:summary(details),details}}
 return {audit,draws_per_pair:B,thresholds,results};
};
const src=pins.map(p=>{const b=execFileSync('git',['show',p.ref+':'+p.path],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==p.blob)throw Error('blob mismatch');return b.toString('utf8')});
console.log(JSON.stringify({...run(src),pins},null,2));
