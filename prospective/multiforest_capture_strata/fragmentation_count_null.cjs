const fs=require('fs');
function analyse(data,draws=9999){
 const sum=a=>a.reduce((s,v)=>s+v,0),mean=a=>sum(a)/a.length;
 const rank=a=>a.map(x=>1+a.filter(y=>y<x).length+(a.filter(y=>y===x).length-1)/2);
 const corr=(a,b)=>{const am=mean(a),bm=mean(b),u=a.map(x=>x-am),v=b.map(x=>x-bm);return sum(u.map((x,i)=>x*v[i]))/Math.sqrt(sum(u.map(x=>x*x))*sum(v.map(x=>x*x)))};
 const records=data.Silva.rows.filter(r=>/^[A-Z][a-z]+ [a-z]+$/.test(r[0])&&sum(r.slice(1,5))===r[5]&&sum(r.slice(6,10))===r[10]).map(r=>({sp:r[0],a:r[5],b:r[10],k:sum(r.slice(2,5))+sum(r.slice(7,10)),w:sum(r.slice(7,10))}));
 let state=20261202;function rng(){state=(state+0x6D2B79F5)|0;let t=state;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296}
 const maxN=Math.max(...records.flatMap(r=>[r.a,r.b]),10),lf=[0];for(let i=1;i<=maxN;i++)lf[i]=lf[i-1]+Math.log(i);
 const logChoose=(n,k)=>k<0||k>n?-Infinity:lf[n]-lf[k]-lf[n-k];
 function ladd(a,b){if(a===-Infinity)return b;if(b===-Infinity)return a;let m=Math.max(a,b);return m+Math.log(Math.exp(a-m)+Math.exp(b-m))}
 function conditional(rows,K){
  const n=rows.length,choices=rows.map(({a,b,k})=>Array.from({length:Math.min(b,k)-Math.max(0,k-a)+1},(_,j)=>{const w=j+Math.max(0,k-a);return{w,logw:logChoose(b,w)+logChoose(a,k-w)}}));
  const dp=Array.from({length:n+1},()=>Array(K+1).fill(-Infinity));dp[n][0]=0;
  for(let i=n-1;i>=0;i--)for(let s=0;s<=K;s++){let z=-Infinity;for(const c of choices[i]){if(c.w>s)break;z=ladd(z,c.logw+dp[i+1][s-c.w])}dp[i][s]=z}
  if(!Number.isFinite(dp[0][K]))throw Error("infeasible");
  const cache=new Map();function cdf(i,s){const key=i+"_"+s;if(cache.has(key))return cache.get(key);let d=[],acc=0;for(const c of choices[i]){if(c.w>s)break;let p=Math.exp(c.logw+dp[i+1][s-c.w]-dp[i][s]);if(p>0){acc+=p;d.push([c.w,acc])}}if(Math.abs(acc-1)>1e-8)throw Error("DP normalization "+acc);d[d.length-1][1]=1;cache.set(key,d);return d}
  return{dp,choices,cdf,draw(){let s=K,ws=[];for(let i=0;i<n;i++){const d=cdf(i,s),u=rng();let l=0,h=d.length-1;while(l<h){const mid=(l+h)>>1;if(d[mid][1]<u)l=mid+1;else h=mid}const w=d[l][0];ws.push(w);s-=w;}if(s!==0||ws.some((w,i)=>w<Math.max(0,rows[i].k-rows[i].a)||w>Math.min(rows[i].b,rows[i].k)))throw Error("margin violation");return ws}}
 }
 const tiny=[{a:3,b:2,k:2},{a:2,b:3,k:3}], tinyK=2,tt=conditional(tiny,tinyK);
 const brute=tt.choices[0].filter(c=>tt.choices[1].some(d=>d.w+c.w===tinyK)).map(c=>Math.exp(c.logw+tt.choices[1].find(d=>d.w+c.w===tinyK).logw));const err=Math.abs(Math.exp(tt.dp[0][tinyK])-sum(brute));if(err>1e-10)throw Error("synthetic enumeration failed");
 function metrics(rows,w,c){
  const x=rows.map((r,i)=>Math.log((r.k-w[i]+c)/(r.a-r.k+w[i]+c))), y=rows.map((r,i)=>Math.log((w[i]+c)/(r.b-w[i]+c)));
  const xm=mean(x),ym=mean(y),u=x.map(v=>v-xm),v=y.map(v=>v-ym),sx=Math.sqrt(mean(u.map(t=>t*t))),sy=Math.sqrt(mean(v.map(t=>t*t)));
  let agree=0,np=0;for(let i=0;i<x.length;i++)for(let j=i+1;j<x.length;j++){const z=(x[i]-x[j])*(y[i]-y[j]);agree+=z>0?1:z<0?0:.5;np++}
  return{rho:corr(rank(x),rank(y)),centered_MSD:mean(u.map((a,i)=>(a-v[i])**2)),sd_ratio:sy/sx,concordance:agree/np};
 }
 function quantiles(a){a=a.filter(Number.isFinite).sort((x,y)=>x-y);return [.025,.5,.975].map(q=>a[Math.floor(q*(a.length-1))])}
 let results=[];
 for(const threshold of [5,10]){
  const rows=records.filter(r=>r.a>=threshold&&r.b>=threshold),K=sum(rows.map(r=>r.w)),sampler=conditional(rows,K),pcs=[.25,.5,1],out=pcs.map(c=>({c,observed:metrics(rows,rows.map(r=>r.w),c),null:[]}));
  for(let j=0;j<draws;j++){let w=sampler.draw();for(const item of out)item.null.push(metrics(rows,w,item.c))}
  for(const item of out){results.push({threshold,n:rows.length,fragment_upper_margin:K,pseudocount:item.c,observed:item.observed,reference:Object.fromEntries(Object.keys(item.observed).map(k=>[k,quantiles(item.null.map(m=>m[k]))])),diagnostic_fraction:Object.fromEntries(Object.keys(item.observed).map(k=>[k,mean(item.null.map(m=>m[k]>=item.observed[k]?1:0))]))})}
 }
 return{status:"DESCRIPTIVE_FINITE_CAPTURE_NULL",draws,seed:20261202,synthetic_enumeration_error:err,results,limits:["Conditional independent allocation working model; not valid significance test with clustered field captures.","One study and aggregate counts; transcription uncertainties remain.","Conditioning eliminates a common habitat shift, not species-specific detection or habitat differences."]};
}
console.log(JSON.stringify(analyse(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2));
