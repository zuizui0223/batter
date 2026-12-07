// Run at repository root
import fs from 'node:fs';
import crypto from 'node:crypto';
const b=fs.readFileSync('prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/gap_profile_transfer.json');
if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex')!=='2d3becb3ee8e732552912c3c872030287d89d1d8')throw Error('input mismatch');
function run(doc){
const sum=(a,f=x=>x)=>a.reduce((s,x)=>s+f(x),0),mean=(a,f=x=>x)=>sum(a,f)/a.length,group=(a,key)=>{let m=new Map();for(const x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
const X=[[-.5,0,.5],[-1/3,2/3,-1/3]],feat=c=>X.map(x=>c.reduce((s,n,i)=>s+n*x[i],0)),lf=[0];for(let i=1;i<=10000;i++)lf[i]=lf[i-1]+Math.log(i);const lc=(n,k)=>lf[n]-lf[k]-lf[n-k];
function tab(r){let t=r.gap.map((x,i)=>x+r.closed[i]),N=sum(r.gap),f=feat(r.gap),states=[];for(let i=Math.max(0,N-t[1]-t[2]);i<=Math.min(t[0],N);i++)for(let j=Math.max(0,N-i-t[2]);j<=Math.min(t[1],N-i);j++){let k=N-i-j,v=feat([i,j,k]);states.push([lc(t[0],i)+lc(t[1],j)+lc(t[2],k),v[0],v[1]])}return {...r,x:r.habitat==="oak"?.5:-.5,states,obs:[sum(t.map((x,i)=>lc(x,r.gap[i]))),...f]}}
function calc(r,a,b){let max=-Infinity;for(let s of r.states)max=Math.max(max,s[0]+a*s[1]+b*s[2]);let z=0,u=0,v=0,uu=0,vv=0;for(let s of r.states){let w=Math.exp(s[0]+a*s[1]+b*s[2]-max);z+=w;u+=w*s[1];v+=w*s[2];uu+=w*s[1]*s[1];vv+=w*s[2]*s[2]}u/=z;v/=z;return{loss:max+Math.log(z)-r.obs[0]-a*r.obs[1]-b*r.obs[2],g:[u-r.obs[1],v-r.obs[2]],h:[Math.max(0,uu/z-u*u),Math.max(0,vv/z-v*v)]}}
const models={A:[[0,0]],A_type:[[0,0],[0,1]],AC:[[0,0],[1,0]],AC_typeA:[[0,0],[1,0],[0,1]],AC_typeAC:[[0,0],[1,0],[0,1],[1,1]]};
function fit(train,model){let D=[];for(const [plot,rr] of group(train,x=>x.plot)){const sg=group(rr,x=>x.sp);for(const tt of sg.values())for(const r of tt)D.push({...r,a:0,b:0,w:100/(sg.size*tt.length*r.n)})}let cs=models[model].map(([ax,typ])=>({ax,typ,v:0,pen:typ?2:.25})),fac=(r,c)=>c.typ?r.x:1;
function grad(c){let g=c.pen*c.v,h=c.pen;for(const r of D){let v=calc(r,r.a,r.b),f=fac(r,c);g+=r.w*v.g[c.ax]*f;h+=r.w*v.h[c.ax]*f*f}return[g,h]}
function obj(c,d){return .5*c.pen*(c.v+d)**2+sum(D,r=>r.w*calc(r,r.a+(c.ax===0?d*fac(r,c):0),r.b+(c.ax===1?d*fac(r,c):0)).loss)}
let iter=0,maxg=0;for(;iter<3000;iter++){for(const c of cs){let [g,h]=grad(c);if(Math.abs(g)<1e-9)continue;let d=Math.max(-2,Math.min(2,-g/h)),old=obj(c,0);for(let back=0;back<40;back++){if(obj(c,d)<=old+1e-12){c.v+=d;for(const r of D)if(c.ax===0)r.a+=d*fac(r,c);else r.b+=d*fac(r,c);break}d*=.5}}maxg=Math.max(...cs.map(c=>Math.abs(grad(c)[0])));if(maxg<1e-7)break}if(maxg>1e-5)throw Error("convergence");const get=x=>[0,1].map(ax=>sum(cs.filter(c=>c.ax===ax),c=>c.v*(c.typ?x:1)));return{iter,maxg,oak:get(.5),pine:get(-.5)}}
let out=[];for(const cut of [1,3]){let raw=doc.results.find(r=>r.cut===cut&&r.lambda===2).records.filter(x=>x.model==="null"),both=[...group(raw,x=>x.sp)].filter(([sp,g])=>new Set(g.map(x=>x.habitat)).size===2).map(([sp])=>sp);
for(const restricted of [false,true]){const T=raw.filter(x=>!restricted||both.includes(x.sp)).map(tab),plots=[...new Set(T.map(x=>x.plot))],hab=Object.fromEntries([...group(T,x=>x.habitat)].map(([h,g])=>[h,new Set(g.map(x=>x.plot)).size]));
if(!plots.length||Object.keys(hab).length!==2||Math.min(...Object.values(hab))<3){out.push({cut,restricted,both,hab,stop:"fewer than 2 training stands per type in every fold"});continue}
let results=[];for(const p of plots){const tr=T.filter(x=>x.plot!==p),te=T.filter(x=>x.plot===p);for(const model of Object.keys(models)){let f=fit(tr,model),g=group(te,x=>x.sp),coeff=te[0].habitat==="oak"?f.oak:f.pine;let loss=mean([...g.values()],tt=>mean(tt,r=>calc(r,...coeff).loss/r.n));results.push({plot:p,habitat:te[0].habitat,model,loss,coeff,fit:f})}}
const summary=Object.keys(models).map(model=>{let g=results.filter(x=>x.model===model);return{model,loss:mean(g,x=>x.loss),oak:mean(g.filter(x=>x.habitat==="oak"),x=>x.loss),pine:mean(g.filter(x=>x.habitat!=="oak"),x=>x.loss),betterA:g.filter(x=>x.loss<results.find(y=>y.plot===x.plot&&y.model==="A").loss-1e-12).length,overall:fit(T,model)}});
out.push({cut,restricted,both,hab,tables:T.length,activity:sum(T,x=>x.n),plots:plots.length,species:[...new Set(T.map(x=>x.sp))],summary,results});
}}return out}
console.log(JSON.stringify(run(JSON.parse(b.toString('utf8'))),null,2));
