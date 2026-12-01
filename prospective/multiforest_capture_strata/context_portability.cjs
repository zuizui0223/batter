const fs=require('fs');
function analyse(silva,marques,peters,draws=9999){
 const sum=a=>a.reduce((s,v)=>s+v,0),mean=a=>sum(a)/a.length,rank=a=>a.map(x=>1+a.filter(y=>y<x).length+(a.filter(y=>y===x).length-1)/2),corr=(a,b)=>{const u=a.map(x=>x-mean(a)),v=b.map(x=>x-mean(b));return sum(u.map((x,i)=>x*v[i]))/Math.sqrt(sum(u.map(x=>x*x))*sum(v.map(x=>x*x)))};
 const ms=marques.output.species.map(x=>x.species);
 const M=marques.input.rows.filter(r=>ms.includes(r[0])).map(r=>({sp:r[0],a:r[2]+r[4],b:r[5]+r[7],k:r[2]+r[5],w:r[5]}));
 if(M.length!==16||M.some(r=>!Number.isInteger(r.k)||r.a<r.k-r.w||r.b<r.w))throw Error("Marques roster invalid");
 const S=silva.Silva.rows.filter(r=>/^[A-Z][a-z]+ [a-z]+$/.test(r[0])&&sum(r.slice(1,5))===r[5]&&sum(r.slice(6,10))===r[10]).map(r=>({sp:r[0],a:r[5],b:r[10],k:sum(r.slice(2,5))+sum(r.slice(7,10)),w:sum(r.slice(7,10))}));
 const maxN=Math.max(10,...S.concat(M).flatMap(r=>[r.a,r.b])),lf=[0];for(let i=1;i<=maxN;i++)lf[i]=lf[i-1]+Math.log(i);
 const lc=(n,k)=>k<0||k>n?-Infinity:lf[n]-lf[k]-lf[n-k];
 function add(a,b){if(a===-Infinity)return b;if(b===-Infinity)return a;return Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)))}
 function sampler(rows,K,rand){
  const n=rows.length,ch=rows.map(({a,b,k})=>Array.from({length:Math.min(b,k)-Math.max(0,k-a)+1},(_,j)=>{let w=j+Math.max(0,k-a);return{w,z:lc(b,w)+lc(a,k-w)}}));
  const dp=Array.from({length:n+1},()=>new Float64Array(K+1).fill(-Infinity));dp[n][0]=0;
  for(let i=n-1;i>=0;i--)for(let s=0;s<=K;s++){let z=-Infinity;for(const c of ch[i]){if(c.w>s)break;z=add(z,c.z+dp[i+1][s-c.w])}dp[i][s]=z}
  if(!Number.isFinite(dp[0][K]))throw Error("infeasible");
  const cache=new Map();let maxerr=0;
  function cdf(i,s){let key=i+"_"+s;if(cache.has(key))return cache.get(key);let d=[],acc=0;for(const c of ch[i]){if(c.w>s)break;let p=Math.exp(c.z+dp[i+1][s-c.w]-dp[i][s]);if(p>0){acc+=p;d.push([c.w,acc])}}maxerr=Math.max(maxerr,Math.abs(acc-1));if(Math.abs(acc-1)>1e-8)throw Error("normalization");d[d.length-1][1]=1;cache.set(key,d);return d}
  return{dp,ch,get error(){return maxerr},draw(){let s=K,v=[];for(let i=0;i<n;i++){let d=cdf(i,s),u=rand(),l=0,h=d.length-1;while(l<h){let mid=(l+h)>>1;if(d[mid][1]<u)l=mid+1;else h=mid}let w=d[l][0];v.push(w);s-=w;}if(s!==0||v.some((w,i)=>w<Math.max(0,rows[i].k-rows[i].a)||w>Math.min(rows[i].b,rows[i].k)))throw Error("margin");return v}};
 }
 let state=20261202;function rng(){state=(state+0x6D2B79F5)|0;let t=state;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296}
 const toy=sampler([{a:3,b:2,k:2},{a:2,b:3,k:3}],2,rng);let brute=sum(toy.ch[0].flatMap(c=>toy.ch[1].filter(d=>c.w+d.w===2).map(d=>Math.exp(c.z+d.z))));const synthetic_error=Math.abs(Math.exp(toy.dp[0][2])-brute);if(synthetic_error>1e-10)throw Error("tiny enumeration");
 function stats(x,y){const u=x.map(v=>v-mean(x)),v=y.map(z=>z-mean(y)),sx=Math.sqrt(mean(u.map(z=>z*z))),sy=Math.sqrt(mean(v.map(z=>z*z)));let ok=0,n=0;for(let i=0;i<x.length;i++)for(let j=i+1;j<x.length;j++){let z=(x[i]-x[j])*(y[i]-y[j]);ok+=z>0?1:z<0?0:.5;n++}return{rho:corr(rank(x),rank(y)),MSD:mean(u.map((a,i)=>(a-v[i])**2)),SD_ratio:sy/sx,concordance:ok/n}};
 function metrics(rows,w,c){return stats(rows.map((r,i)=>Math.log((r.k-w[i]+c)/(r.a-r.k+w[i]+c))),rows.map((r,i)=>Math.log((w[i]+c)/(r.b-w[i]+c))))}
 const q=a=>{a=a.slice().sort((x,y)=>x-y);return [.025,.5,.975].map(p=>a[Math.floor(p*(a.length-1))])};
 const cohorts=[{study:"Silva",gate:">=5 captures/context",rows:S.filter(r=>r.a>=5&&r.b>=5)},{study:"Silva",gate:">=10 captures/context",rows:S.filter(r=>r.a>=10&&r.b>=10)},{study:"Marques",gate:"fixed prior 16 (including middle layer for admission)",rows:M},{study:"Marques",gate:">=5 endpoint passes/context",rows:M.filter(r=>r.a>=5&&r.b>=5)},{study:"Marques",gate:">=10 endpoint passes/context",rows:M.filter(r=>r.a>=10&&r.b>=10)}];
 const results=[];for(const co of cohorts){const {rows}=co,K=sum(rows.map(r=>r.w)),ss=sampler(rows,K,rng),cs=[.25,.5,1],r=cs.map(c=>({c,observed:metrics(rows,rows.map(r=>r.w),c),draws:[]}));for(let j=0;j<draws;j++){const w=ss.draw();for(const a of r)a.draws.push(metrics(rows,w,a.c))}for(const z of r){let ref=Object.fromEntries(Object.keys(z.observed).map(k=>[k,q(z.draws.map(a=>a[k]))]));results.push({study:co.study,gate:co.gate,n:rows.length,genera:new Set(rows.map(r=>r.sp.split(" ")[0])).size,endpoint_totals:[sum(rows.map(r=>r.a)),sum(rows.map(r=>r.b))],fixed_upper_target:K,pseudocount:z.c,observed:z.observed,reference:ref,observed_to_null_median_MSD:z.observed.MSD/ref.MSD[1],observed_rho_below_reference:z.observed.rho<ref.rho[0],observed_MSD_above_reference:z.observed.MSD>ref.MSD[2],max_normalization_error:ss.error})}}
 const p=peters.rows.filter(r=>r.slice(1,5).every(x=>x>0)&&r[1]+r[2]>=5&&r[3]+r[4]>=5);
 const pStats=(rows,rate)=>{let x=rows.map(r=>rate?Math.log(r[8]/r[7]):Math.log((r[4]+.5)/(r[3]+.5))),y=rows.map(r=>rate?Math.log(r[6]/r[5]):Math.log((r[2]+.5)/(r[1]+.5)));return{n:rows.length,genera:new Set(rows.map(r=>r[0].split(" ")[0])).size,...stats(x,y)}};
 const pr=p.filter(r=>r[0]!=="Artibeus lituratus"),v=peters.vegetation;
 return{status:"SECONDARY_AGGREGATE_DIAGNOSTIC",seed:20261202,draws,synthetic_error,results,peters:{primary_counts:pStats(pr,false),same_rows_printed_rates:pStats(pr,true),count_only_with_anomaly:pStats(p,false),lower_density_pct:100*(v.logged.lower/v.unlogged.lower-1),upper_density_pct:100*(v.logged.upper/v.unlogged.upper-1),upper_lower_ratio_unlogged:v.unlogged.upper/v.unlogged.lower,upper_lower_ratio_logged:v.logged.upper/v.logged.lower,upper_lower_ratio_pct:100*((v.logged.upper/v.logged.lower)/(v.unlogged.upper/v.unlogged.lower)-1),note:"partial explicit-cell cohort; no full source readmission or cross-study moderator estimate"}};
}
const read=p=>JSON.parse(fs.readFileSync(p,'utf8'));console.log(JSON.stringify(analyse(read(process.argv[2]),read(process.argv[3]),read(process.argv[4])),null,2));
