// Published Table 1; aggregate reanalysis, not new field data.
const input={
  "doi": "10.1017/S0266467404006145",
  "effort": [
    [
      972,
      1080
    ],
    [
      1201.25,
      1800.75
    ]
  ],
  "rows": [
    [
      "Eidolon helvum",
      111.8,
      0,
      0,
      0,
      26
    ],
    [
      "Epomops buettikoferi",
      90.9,
      16,
      1,
      12,
      16
    ],
    [
      "Hypsignathus monstrosus",
      114.9,
      41,
      30,
      13,
      18
    ],
    [
      "Megaloglossus woermanni",
      39.8,
      2,
      0,
      4,
      1
    ],
    [
      "Myonycteris torquata",
      59,
      11,
      53,
      27,
      183
    ],
    [
      "Nanonycteris veldkampi",
      49.7,
      0,
      14,
      1,
      30
    ],
    [
      "Scotonycteris ophiodon",
      76.3,
      1,
      4,
      0,
      12
    ],
    [
      "Scotonycteris zenkeri",
      51.4,
      5,
      1,
      5,
      5
    ]
  ]
};
const run=function run(d){
const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length,assert=(a,m)=>{if(!a)throw Error(m)},rng=seed=>{let a=seed>>>0;return ()=>{a=(a+0x6D2B79F5)>>>0;let t=a;t=Math.imul(t^t>>>15,t|1);t^=t+Math.imul(t^t>>>7,t|61);return ((t^t>>>14)>>>0)/4294967296}};
let checks=0;
function check(a,b,t=1e-9){checks++;assert(Math.abs(a-b)<t,"check "+a+" "+b)}
for(let [i,n] of [[2,76],[3,103],[4,62],[5,291]])check(sum(d.rows.map(r=>r[i])),n);
check(sum(d.effort.flat()),5054);
const transforms=["effort_raw","raw","effort_pseudo","cap30_pseudo"];
function q(h,n,e,t){if(t==="raw")e=1;if(t==="effort_pseudo")return (h+.5)/(h+.5+e*(n-h+.5));if(t==="cap30_pseudo"){let m=Math.min(n,30);return (h*m/n+.5)/(h*m/n+.5+e*((n-h)*m/n+.5))}return h/(h+e*(n-h))}
function geom(q,x,w){let m=sum(q.map((v,i)=>v*w[i])),u=sum(x.map((v,i)=>v*w[i])),S=sum(q.map((v,i)=>w[i]*(v-m)**2)),V=sum(x.map((v,i)=>w[i]*(v-u)**2)),C=sum(q.map((v,i)=>w[i]*(v-m)*(x[i]-u))),R=S/(m*(1-m)),G=S>1e-15?C*C/(S*V):0,F=C*C/(m*(1-m)*V);check(F,R*G);return {F,R,G}}
function rank(a,b){let n=0,z=0;for(let i=0;i<a.length;i++)for(let j=0;j<i;j++){let t=(a[i]-a[j])*(b[i]-b[j]);z+=Math.abs(t)<1e-12?.5:+(t>0);n++}return z/n}
function cor(a,b){let x=mean(a),y=mean(b);return sum(a.map((v,i)=>(v-x)*(b[i]-y)))/Math.sqrt(sum(a.map(v=>(v-x)**2))*sum(b.map(v=>(v-y)**2)))}
function lse(a){let m=Math.max(...a);return Number.isFinite(m)?m+Math.log(sum(a.map(v=>Math.exp(v-m)))):-Infinity}
const fact=[0];for(let i=1;i<=1000;i++)fact.push(fact[i-1]+Math.log(i));
function lc(n,k){return k<0||k>n?-Infinity:fact[n]-fact[k]-fact[n-k]}
function analyze(rows,seed){
let n=rows.map(r=>r[2]+r[3]),m=rows.map(r=>r[4]+r[5]),h=rows.map(r=>r[3]),j=rows.map(r=>r[5]),K=h.map((x,i)=>x+j[i]),T=sum(h),E=d.effort.map(x=>x[1]/x[0]),N=rows.length,w=n.map(()=>1/N);
let choices=n.map((a,i)=>Array.from({length:Math.min(a,K[i])-Math.max(0,K[i]-m[i])+1},(_,k)=>{let z=k+Math.max(0,K[i]-m[i]);return {z,l:lc(a,z)+lc(m[i],K[i]-z)}}));
let D=Array.from({length:N+1},()=>Array(T+1).fill(-Infinity));D[N][0]=0;
for(let i=N-1;i>=0;i--)for(let t=0;t<=T;t++)D[i][t]=lse(choices[i].filter(o=>o.z<=t).map(o=>o.l+D[i+1][t-o.z]));
assert(Number.isFinite(D[0][T]),"normalizer");
let U=rng(seed);function draw(){let t=T,a=[];for(let i=0;i<N;i++){let z=choices[i].filter(o=>o.z<=t&&Number.isFinite(D[i+1][t-o.z])).map(o=>({z:o.z,p:Math.exp(o.l+D[i+1][t-o.z]-D[i][t])}));check(sum(z.map(o=>o.p)),1,1e-8);let u=U(),v=z[z.length-1].z;for(let o of z){u-=o.p;if(u<=0){v=o.z;break}}a.push(v);t-=v}check(t,0);return a}
function evaluate(H,J,t,trait){let x=rows.map(r=>trait==="log"?Math.log(r[1]):r[1]),a=H.map((v,i)=>q(v,n[i],E[0],t)),b=J.map((v,i)=>q(v,m[i],E[1],t)),A=geom(a,x,w),B=geom(b,x,w),dr=(B.R-A.R)*(B.G+A.G)/2,dg=(B.G-A.G)*(B.R+A.R)/2;check(B.F-A.F,dr+dg);let weighted=[geom(a,x,n.map(v=>v/sum(n))),geom(b,x,m.map(v=>v/sum(m)))];return {A,B,delta:B.F-A.F,Rterm:dr,Gterm:dg,rank:rank(a,b),pearson:cor(a,b),weighted_F:weighted.map(o=>o.F)}}
let sim=Array.from({length:3999},draw),out={};for(let t of transforms)for(let trait of ["log","raw"]){let obs=evaluate(h,j,t,trait),s=sim.map(H=>evaluate(H,K.map((z,i)=>z-H[i]),t,trait)),v=s.map(z=>Math.abs(z.delta)).sort((a,b)=>a-b);out[t+"_"+trait]={obs,reference:{mean:mean(v),q025:v[Math.floor(.025*(v.length-1))],q975:v[Math.floor(.975*(v.length-1))],upper_tail:(1+v.filter(z=>z>=Math.abs(obs.delta)-1e-12).length)/(v.length+1),rank_mean:mean(s.map(z=>z.rank))}}}return {taxa:rows.map(r=>r[0]),n1996:sum(n),n1997:sum(m),out}
}
let results={};for(let c of [1,5,10])results[c]=analyze(d.rows.filter(r=>r[2]+r[3]>=c&&r[4]+r[5]>=c),20261212+c);
return {checks,results};
};
console.log(JSON.stringify({input,...run(input)},null,2));
