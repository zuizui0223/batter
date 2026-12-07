// Run from repository root: node prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/gap_profile_transfer.mjs
import fs from 'node:fs';
import zlib from 'node:zlib';
import crypto from 'node:crypto';
const input=fs.readFileSync('prospective/batter_vertical_db/reversal_v4/erasmy_species_act.csv.gz');
if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+input.length+'\0'),input])).digest('hex')!=='fc1ab4139bc9a91da9512b01eb2c366438ef1af9')throw Error('pinned source blob mismatch');
function analyze(csv){
const [head,...lines]=csv.trim().split(/\r?\n/),cols=head.split(","),raw=lines.map(l=>{const v=l.split(",");if(v.length!==cols.length)throw Error("width");return Object.fromEntries(cols.map((k,i)=>[k,v[i]]))});
const sum=(a,f=x=>x)=>a.reduce((s,x)=>s+f(x),0),mean=(a,f=x=>x)=>sum(a,f)/a.length,group=(a,key)=>{let m=new Map();for(const x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
const codes=["Pnat","Ppyg","Vmur","Mnat","Mdas","Bbar","Mdau","Ppip","Enil","Nlei","Nnoc","Eser","Malc"],bands=["low","mid","high"],X=[[-.5,0,.5],[-1/3,2/3,-1/3]];
const blocks=group(raw,x=>x.plot_def+"|"+x.date),obs=[];let complete=0;
for(const [key,g] of blocks){if(new Set(g.map(x=>x.structure+"|"+x.height)).size!==g.length)throw Error("duplicate device");if(g.length!==6)continue;const a=bands.map(h=>g.find(x=>x.structure==="gap"&&x.height===h)),b=bands.map(h=>g.find(x=>x.structure==="closed canopy"&&x.height===h));if([...a,...b].some(x=>!x))throw Error("bad six rows");complete++;
for(const sp of codes){let gap=a.map(x=>+x[sp]),closed=b.map(x=>+x[sp]);if([...gap,...closed].some(n=>!Number.isInteger(n)||n<0))throw Error("invalid count");obs.push({plot:a[0].plot_def,date:a[0].date,habitat:a[0].habitat,sp,gap,closed,ng:sum(gap),nc:sum(closed),n:sum(gap)+sum(closed)})}}
const lf=[0];for(let i=1;i<=sum(obs,x=>x.n);i++)lf[i]=lf[i-1]+Math.log(i);
const lc=(n,k)=>lf[n]-lf[k]-lf[n-k],feat=c=>X.map(x=>sum(c,(n)=>0)+c.reduce((s,n,i)=>s+n*x[i],0));
function table(r){let t=r.gap.map((x,i)=>x+r.closed[i]),f=feat(r.gap),states=[];for(let i=Math.max(0,r.ng-t[1]-t[2]);i<=Math.min(t[0],r.ng);i++)for(let j=Math.max(0,r.ng-i-t[2]);j<=Math.min(t[1],r.ng-i);j++){let k=r.ng-i-j,c=[i,j,k],v=feat(c);states.push([lc(t[0],i)+lc(t[1],j)+lc(t[2],k),v[0],v[1]])}return {...r,states,observed:[sum(t.map((x,i)=>lc(x,r.gap[i]))),...f]}}
function calc(r,a,b){let max=-Infinity;for(let s of r.states)max=Math.max(max,s[0]+a*s[1]+b*s[2]);let z=0,u=0,v=0,uu=0,vv=0,uv=0;for(let s of r.states){let w=Math.exp(s[0]+a*s[1]+b*s[2]-max);z+=w;u+=w*s[1];v+=w*s[2];uu+=w*s[1]*s[1];vv+=w*s[2]*s[2];uv+=w*s[1]*s[2]}u/=z;v/=z;return {loss:max+Math.log(z)-r.observed[0]-a*r.observed[1]-b*r.observed[2],g:[u-r.observed[1],v-r.observed[2]],h:[Math.max(0,uu/z-u*u),Math.max(0,vv/z-v*v)]}}
const models=["null","common_A","common_C","common_AC","species_A","species_C","species_AC"];
function fit(train,model,lambda){const byPlot=group(train,x=>x.plot),D=[];for(const [plot,rr] of byPlot){const ss=group(rr,x=>x.sp);for(const [sp,tt] of ss)for(const r of tt)D.push({...r,a:0,b:0,w:100/(ss.size*tt.length*r.n)})}
const coords=[],commonAx=model==="null"?[]:model==="common_A"?[0]:model==="common_C"?[1]:[0,1];
for(const ax of commonAx)coords.push({kind:"common",ax,rr:D,v:0,pen:.25});
const specAx=model==="species_A"?[0]:model==="species_C"?[1]:model==="species_AC"?[0,1]:[];
for(const [sp,rr] of group(D,x=>x.sp))for(const ax of specAx)coords.push({kind:"species",sp,ax,rr,v:0,pen:lambda});
function grad(c){let g=c.pen*c.v,h=c.pen;for(const r of c.rr){let v=calc(r,r.a,r.b);g+=r.w*v.g[c.ax];h+=r.w*v.h[c.ax]}return [g,h]}
function obj(c,d){return .5*c.pen*(c.v+d)**2+sum(c.rr,r=>r.w*calc(r,r.a+(c.ax===0?d:0),r.b+(c.ax===1?d:0)).loss)}
let iter=0,maxg=0;if(coords.length)for(;iter<3000;iter++){for(const c of coords){let [g,h]=grad(c);if(Math.abs(g)<1e-9)continue;let d=Math.max(-2,Math.min(2,-g/h)),old=obj(c,0);for(let back=0;back<40;back++){if(obj(c,d)<=old+1e-12){c.v+=d;for(const r of c.rr)if(c.ax===0)r.a+=d;else r.b+=d;break;}d*=.5}}
maxg=Math.max(...coords.map(c=>Math.abs(grad(c)[0])));if(maxg<1e-7)break;}
if(maxg>1e-5)throw Error("convergence "+model+" "+maxg);
let common=[0,0],spcoef={};for(const c of coords){if(c.kind==="common")common[c.ax]=c.v;else{if(!spcoef[c.sp])spcoef[c.sp]=[0,0];spcoef[c.sp][c.ax]=c.v}}
return {common,spcoef,iter,maxg,known:[...new Set(train.map(x=>x.sp))]};}
function run(cut,lambda){let T=obs.filter(x=>x.ng>=cut&&x.nc>=cut&&x.gap.filter((v,i)=>v+x.closed[i]>0).length>=2).map(table),plots=[...new Set(T.map(x=>x.plot))],records=[],fits=[];
for(const plot of plots){let tr=T.filter(x=>x.plot!==plot),te=T.filter(x=>x.plot===plot);for(const model of models){const f=fit(tr,model,lambda);fits.push({plot,model,...f});for(const r of te){let d=f.spcoef[r.sp]||[0,0],a=f.common[0]+d[0],b=f.common[1]+d[1];records.push({plot:r.plot,date:r.date,sp:r.sp,habitat:r.habitat,model,n:r.n,gap:r.gap,closed:r.closed,known:f.known.includes(r.sp),A:a,C:b,loss:calc(r,a,b).loss/r.n})}}}
const scores=[];for(const [key,rr] of group(records,x=>x.plot+"|"+x.model)){const [plot,model]=key.split("|");let sp=group(rr,x=>x.sp);scores.push({plot,model,species:sp.size,nights:new Set(rr.map(x=>x.date)).size,tables:rr.length,activity:sum(rr,x=>x.n),loss:mean([...sp.values()],g=>mean(g,x=>x.loss))})}
const agg=models.map(model=>{let a=scores.filter(x=>x.model===model);return{model,plots:a.length,loss:mean(a,x=>x.loss),better_null:a.filter(x=>x.loss<scores.find(y=>y.plot===x.plot&&y.model==="null").loss-1e-12).length,better_common_AC:a.filter(x=>x.loss<scores.find(y=>y.plot===x.plot&&y.model==="common_AC").loss-1e-12).length}});
const overall=models.map(model=>({model,...fit(T,model,lambda)}));
return {cut,lambda,tables:T.length,plots:plots.length,species:[...new Set(T.map(x=>x.sp))],activity:sum(T,x=>x.n),support:[...group(T,x=>x.plot)].map(([plot,rr])=>({plot,tables:rr.length,nights:new Set(rr.map(x=>x.date)).size,species:[...new Set(rr.map(x=>x.sp))],activity:sum(rr,x=>x.n)})),scores,aggregate:agg,overall,fits,records};
}
// Exact score check: at A=C=0, Vandermonde identity and finite-difference gradient.
const toy=table({gap:[2,1,1],closed:[1,2,2],ng:4,nc:5,n:9}),f=calc(toy,0,0);if(Math.abs(f.loss-(lc(9,4)-sum([lc(3,2),lc(3,1),lc(3,1)])))>1e-10)throw Error("Vandermonde");
const eps=1e-5,t=calc(toy,.4,-.3),ga=(calc(toy,.4+eps,-.3).loss-calc(toy,.4-eps,-.3).loss)/(2*eps),gc=(calc(toy,.4,-.3+eps).loss-calc(toy,.4,-.3-eps).loss)/(2*eps);if(Math.max(Math.abs(ga-t.g[0]),Math.abs(gc-t.g[1]))>1e-7)throw Error("gradient");
return{raw:raw.length,blocks:blocks.size,complete,all_exact_activity:sum(obs,x=>x.n),all_gap_activity:sum(obs,x=>x.ng),all_closed_activity:sum(obs,x=>x.nc),plot_count:new Set(obs.map(x=>x.plot)).size,all_species_night_rows:obs.length,checks:{vandermonde:true,gradient:true},results:[[1,2],[1,.5],[1,8],[3,2]].map(([cut,l])=>run(cut,l))};
}
console.log(JSON.stringify(analyze(zlib.gunzipSync(input).toString('utf8')),null,2));
