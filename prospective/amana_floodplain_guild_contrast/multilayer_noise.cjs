// node multilayer_noise.cjs silva2020_table1.csv MULTILAYER_COMPONENT_RESULT.json
function noiseReference(silva,previous){
 const parse=s=>{let [h,...a]=s.trim().split(/\r?\n/).map(x=>x.split(","));return a.map(r=>{if(r.length!==h.length)throw Error("csv width");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}, sum=a=>a.reduce((s,x)=>s+x,0), avg=a=>sum(a)/a.length, sd=a=>Math.sqrt(avg(a.map(x=>(x-avg(a))**2))), dot=(a,b)=>sum(a.map((v,i)=>v*b[i])), corr=(a,b)=>{let s=sd(a)*sd(b);return s<1e-15?null:avg(a.map((v,i)=>(v-avg(a))*(b[i]-avg(b))))/s};
 const cols=["u","lm","um","sc"], rs=parse(silva).map(r=>({species:r.species,CF:cols.map(k=>+r["cf_"+k]),F:cols.map(k=>+r["f_"+k]),tot:[+r.cf_total,+r.f_total]})).filter(r=>sum(r.CF)===r.tot[0]&&sum(r.F)===r.tot[1]&&!/(^|_)(cf|sp|spp|aff)(_|$)/.test(r.species));
 let checks=0,maxError=0;function check(a,b){let d=Math.abs(a-b);maxError=Math.max(maxError,d);checks++;if(d>1e-10||!Number.isFinite(d))throw Error("check "+a+" "+b)}
 const axes=["mean","sd","width","L","Q","C"], basis=[[-3,-1,1,3].map(v=>v/Math.sqrt(20)),[.5,-.5,-.5,.5],[-1,3,-3,1].map(v=>v/Math.sqrt(20))],x=[0,1/3,2/3,1],x2=[0,1,4,9],rank=[0,1,2,3];
 function feat(a,h){let n=a.map(v=>v+h),p=n.map(v=>v/sum(n)),mu=dot(p,x),vv=dot(p,x.map(t=>(t-mu)**2)),z=n.map(Math.log);return [mu,Math.sqrt(vv),vv/(mu*(1-mu)),...basis.map(b=>dot(b,z))]}
 function stats(counts,h){let a=counts.map(r=>feat(r.CF,h)),b=counts.map(r=>feat(r.F,h));let out={};for(let k=0;k<axes.length;k++){let u=a.map(r=>r[k]),v=b.map(r=>r[k]);out[axes[k]]={r:corr(u,v),stdAbs:sd(u)>1e-12?avg(u.map((t,i)=>Math.abs(t-v[i])))/sd(u):null}}out.LminusC={r:out.L.r-out.C.r};out.LminusQ={r:out.L.r-out.Q.r};return out}
 let maxN=Math.max(...rs.flatMap(r=>r.CF.map((v,i)=>v+r.F[i]))),lf=[0];for(let i=1;i<=maxN;i++)lf.push(lf[i-1]+Math.log(i));const lc=(n,k)=>lf[n]-lf[k]-lf[n-k];
 let seed=581029,rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296};
 function states(r){let m=r.CF.map((v,i)=>v+r.F[i]),f=r.F,N=sum(f),S=dot(f,rank),T=dot(f,x2),all=[],a2=[];for(let j=0;j<=Math.min(m[3],N);j++)for(let k=0;k<=Math.min(m[2],N-j);k++){let w=S-2*k-3*j,z=N-w-k-j,v=[z,w,k,j];if(v.every((n,i)=>n>=0&&n<=m[i]&&Number.isInteger(n))){let obj={v,lw:sum(v.map((n,i)=>lc(m[i],n)))};all.push(obj);if(dot(v,x2)===T)a2.push(obj)}}
 function dist(a){if(!a.some(o=>o.v.every((v,i)=>v===f[i])))throw Error("observed not supported");let max=Math.max(...a.map(o=>o.lw)),w=a.map(o=>Math.exp(o.lw-max)),den=sum(w),p=w.map(v=>v/den),cdf=[],c=0;for(let v of p){c+=v;cdf.push(c)}check(c,1);let top=dot(p,a.map(o=>o.v[3])),second=dot(p,a.map(o=>dot(o.v,x2)));return {a,cdf,top,second}}
 return {m,N,S,T,N1:dist(all),N2:dist(a2)};
 }
 function draw0(q){let m=[...q.m],n=sum(m),out=[0,0,0,0],take=Math.min(q.N,n-q.N),reverse=q.N>n-q.N;for(let k=0;k<take;k++){let j=rand()*(n-k),s=0;for(let t=0;t<4;t++){s+=m[t];if(j<s){out[t]++;m[t]--;break}}}return reverse?q.m.map((v,i)=>v-out[i]):out}
 function draw(q,k){if(k==="N0")return draw0(q);let d=q[k],u=rand(),i=d.cdf.findIndex(x=>u<x);return d.a[i<0?d.a.length-1:i].v}
 function quantile(a,p){let b=a.slice().sort((x,y)=>x-y),i=(b.length-1)*p,j=Math.floor(i);return b[j]+(b[Math.min(j+1,b.length-1)]-b[j])*(i-j)}
 function summarize(a,o,tail){let z=a.filter(v=>v!==null&&Number.isFinite(v));return {n:z.length,median:quantile(z,.5),range95:[quantile(z,.025),quantile(z,.975)],observed:o,lowerTail:(1+z.filter(v=>v<=o+1e-12).length)/(1+z.length),upperTail:(1+z.filter(v=>v>=o-1e-12).length)/(1+z.length),tail}}
 const rows=rs.map(r=>({...r,q:states(r)})),result=[];
 for(let cut of [5,10,20]){
 let eligible=rows.filter(r=>r.tot.every(n=>n>=cut)),hs=[.5,.25,1],observed=Object.fromEntries(hs.map(h=>[h,stats(eligible,h)]));
 for(let h of hs){let old=previous.arms.find(a=>a.cut===cut&&a.h===h);if(!old||old.n!==eligible.length||old.species.some((s,i)=>s!==eligible[i].species))throw Error("roster mismatch");for(let k of axes){check(observed[h][k].r,old.repetition[k].pearson);check(observed[h][k].stdAbs,old.repetition[k].standardizedAbs)}}
 const old=previous.arms.find(a=>a.cut===cut&&a.h===.5);
 for(let r of eligible){let o=old.conditional.find(x=>x.species===r.species);check(r.q.N1.a.length,o.width.states);check(r.q.N2.a.length,o.shape.states);check(r.q.N1.second,o.width.expected);check(r.q.N2.top,o.shape.expected)}
 let byNull={};
 for(let k of ["N0","N1","N2"]){let storage=Object.fromEntries(hs.map(h=>[h,Object.fromEntries([...axes,"LminusC","LminusQ"].map(a=>[a,{r:[],stdAbs:[]}]))]));for(let t=0;t<1999;t++){
 let d=eligible.map(r=>{let F=draw(r.q,k),CF=r.q.m.map((x,i)=>x-F[i]);if(t<3){check(sum(F),r.q.N);if(k!=="N0")check(dot(F,rank),r.q.S);if(k==="N2")check(dot(F,x2),r.q.T);if(F.some((v,i)=>v<0||v>r.q.m[i]))throw Error("invalid sample")}return {CF,F}});
 for(let h of hs){let s=stats(d,h);for(let a in s){storage[h][a].r.push(s[a].r);if(a in observed[h]&&"stdAbs" in s[a])storage[h][a].stdAbs.push(s[a].stdAbs)}}
 }
 byNull[k]=Object.fromEntries(hs.map(h=>[h,Object.fromEntries(Object.entries(storage[h]).map(([a,v])=>[a,{r:summarize(v.r,observed[h][a].r,a.startsWith("Lminus")?"upper":"lower"),...(v.stdAbs.length?{stdAbs:summarize(v.stdAbs,observed[h][a].stdAbs,"upper")}:{})}]))]));
 }
 result.push({cut,n:eligible.length,species:eligible.map(r=>r.species),observed,byNull});
 }
 return {draws:1999,seed:581029,checks,maxError,results:result,limits:"Conditional count reference only; independent record allocation within species, pooled margins and habitat totals. Not biological replication or uncertainty estimate under clustered sampling."};
}
if(require.main===module){const fs=require('fs');const [a,b]=process.argv.slice(2);console.log(JSON.stringify(noiseReference(fs.readFileSync(a,'utf8'),JSON.parse(fs.readFileSync(b,'utf8'))),null,2));}
