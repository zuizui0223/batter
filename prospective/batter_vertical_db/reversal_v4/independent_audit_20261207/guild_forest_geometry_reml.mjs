// Use at repository root; original files pinned. This source includes the adapted REML implementation.
import fs from 'node:fs';import crypto from 'node:crypto';
function prepGeometry(input,csv,quality,alt){
 const md=csv.trim().split(/\r?\n/).slice(1).map(l=>{let z=l.split(",");return{forest:z[0],lower:[+z[1],+z[2]],upper:[+(alt&&z[5]!==""?z[5]:z[3]),+(alt&&z[6]!==""?z[6]:z[4])],quality:z[7]}});
 const m=new Map(md.filter(r=>r.quality==="bounded"||(quality==="expanded"&&r.quality==="top_proxy")).map(r=>[r.forest,{...r,gap:(r.upper[0]+r.upper[1]-r.lower[0]-r.lower[1])/2}]));
 const z=[...m.values()].map(r=>r.gap),mean=z.reduce((a,b)=>a+b,0)/z.length,sd=Math.sqrt(z.reduce((a,b)=>a+(b-mean)**2,0)/z.length);
 if(m.size<5||sd<=0)throw Error("metadata support");
 return {...input,geometry:[...m.values()].map(r=>({...r,z:(r.gap-mean)/sd})),rows:input.rows.filter(r=>m.has(r.forest)).map(r=>({...r,geometry_z:(m.get(r.forest).gap-mean)/sd}))};
}
function analysis(input,settings){
const dot=(a,b)=>{let z=0;for(let i=0;i<a.length;i++)z+=a[i]*b[i];return z},sum=a=>a.reduce((s,x)=>s+x,0),maxabs=a=>Math.max(...Array.from(a,Math.abs));
function prep(rows,cap,cfg){
const n=rows.length,y=Float64Array.from(rows,r=>Math.log((Math.min(cap,r.n)*r.high/r.n+.5)/(Math.min(cap,r.n)*r.low/r.n+.5)/r.e)),v=Float64Array.from(rows,r=>1/(Math.min(cap,r.n)*r.high/r.n+.5)+1/(Math.min(cap,r.n)*r.low/r.n+.5));
let K={};const z=Float64Array.from(rows,r=>r.geometry_z);for(const name of ["P","S","F","SF","GF","G","PF","GenF","FamF","FruitF","GZ"])K[name]=new Float64Array(n*n);
let taxa=rows.map(r=>input.taxa[r.tip]),merged=g=>/frugivore/.test(g)?"fruit":g;
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let a=rows[i],b=rows[j],x=taxa[i],z=taxa[j],f=a.forest===b.forest,s=a.tip===b.tip,g=x.guild===z.guild,p=input.K[a.tip][b.tip];let vals={P:p,S:+s,F:+f,SF:+(s&&f),GF:+(f&&g),G:+g,PF:f?p:0,GenF:+(f&&x.genus===z.genus),FamF:+(f&&x.family===z.family),FruitF:+(f&&merged(x.guild)===merged(z.guild)),GZ:g?a.geometry_z*b.geometry_z:0};for(const name of Object.keys(K)){K[name][i*n+j]=K[name][j*n+i]=vals[name]}}
return{n,y,v,K,rows,z,fixed:cfg.fixed};
}
function fit(D,names,starts){
const {n,y,v,K}=D,kernels=names.map(k=>K[k]),p=names.length,one=new Float64Array(n).fill(1);
function evaluate(theta,gradient=true,details=false){
 let L=new Float64Array(n*n);
 for(let i=0;i<n;i++){let o=i*n;for(let j=0;j<=i;j++){let q=o+j,z=i===j?v[i]:0;for(let a=0;a<p;a++)z+=theta[a]*kernels[a][q];let oj=j*n;for(let k=0;k<j;k++)z-=L[o+k]*L[oj+k];if(i===j){if(!(z>0))throw Error("not SPD");L[q]=Math.sqrt(z)}else L[q]=z/L[oj+j]}}
 function solve(b){let x=Float64Array.from(b);for(let i=0;i<n;i++){let z=x[i],o=i*n;for(let j=0;j<i;j++)z-=L[o+j]*x[j];x[i]=z/L[o+i]}for(let i=n-1;i>=0;i--){let z=x[i];for(let j=i+1;j<n;j++)z-=L[j*n+i]*x[j];x[i]=z/L[i*n+i]}return x}
 let a=solve(y),b=solve(one),xx=sum(b),mu=sum(a)/xx,alpha=a.map((x,i)=>x-mu*b[i]),ld=Math.log(xx),geom=null,c=null,p00=1/xx,p01=0,p11=0;
 if(D.fixed){c=solve(D.z);let xz=sum(c),zz=dot(D.z,c),det=xx*zz-xz*xz;if(!(det>1e-10))throw Error("singular fixed design");p00=zz/det;p01=-xz/det;p11=xx/det;let u=sum(a),w=dot(D.z,a);mu=p00*u+p01*w;geom=p01*u+p11*w;alpha=a.map((x,i)=>x-mu*b[i]-geom*c[i]);ld=Math.log(det);}
 let obj=.5*(2*sum(Array.from({length:n},(_,i)=>Math.log(L[i*n+i])))+ld+dot(y,alpha));
 if(!gradient)return {obj,mu,geom,alpha,b,xx};
 // inverse triangular, then symmetric projected inverse; exact analytic gradient
 let W=new Float64Array(n*n);for(let i=0;i<n;i++){let o=i*n;W[o+i]=1/L[o+i];for(let j=0;j<i;j++){let s=0;for(let k=j;k<i;k++)s+=L[o+k]*W[k*n+j];W[o+j]=-s/L[o+i]}}
 let grad=new Float64Array(p);for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let z=0;for(let k=i;k<n;k++)z+=W[k*n+i]*W[k*n+j];let proj=p00*b[i]*b[j]+(D.fixed?p01*(b[i]*c[j]+c[i]*b[j])+p11*c[i]*c[j]:0);let q=(z-proj-alpha[i]*alpha[j])*(i===j?.5:1);for(let a=0;a<p;a++)grad[a]+=q*kernels[a][i*n+j]}
 return {obj,grad,mu,geom,alpha,b,xx}
}
function opt(start){
 let t=Float64Array.from(start),cur=evaluate(t),H=new Float64Array(p*p),it=0;
 function reset(){H.fill(0);for(let i=0;i<p;i++)H[i*p+i]=.03+Math.max(.02,t[i])*.2}
 reset();let kkt=Infinity,fail=null;
 for(;it<240;it++){
 let g=cur.grad,free=Array.from({length:p},(_,i)=>!(t[i]<1e-9&&g[i]>0)),pg=g.map((x,i)=>free[i]?x:0);kkt=maxabs(pg);if(kkt<2e-5)break;
 let d=new Float64Array(p);for(let i=0;i<p;i++)if(free[i])for(let j=0;j<p;j++)if(free[j])d[i]-=H[i*p+j]*g[j];for(let i=0;i<p;i++)if(t[i]<1e-9&&d[i]<0)d[i]=0;
 if(dot(d,g)>=-1e-14){reset();d=pg.map((x,i)=>-H[i*p+i]*x)}
 let next,ev,step=1,accepted=false;
 for(let ls=0;ls<35;ls++,step*=.5){next=t.map((x,i)=>Math.max(0,x+step*d[i]));let delta=next.map((x,i)=>x-t[i]),gd=dot(g,delta);if(gd>=0)continue;ev=evaluate(next,false);if(ev.obj<=cur.obj+1e-4*gd+1e-12){accepted=true;break}}
 if(!accepted){reset();d=pg.map(x=>-x);for(let ls=0,step=.02;ls<40;ls++,step*=.5){next=t.map((x,i)=>Math.max(0,x+step*d[i]));let delta=next.map((x,i)=>x-t[i]),gd=dot(g,delta);if(gd>=0)continue;ev=evaluate(next,false);if(ev.obj<=cur.obj+1e-4*gd+1e-12){accepted=true;break}}}
 if(!accepted){fail="line search";break}
 ev=evaluate(next);let s=next.map((x,i)=>x-t[i]),q=ev.grad.map((x,i)=>x-g[i]),ys=dot(q,s);
 if(ys>1e-12){let Hy=new Float64Array(p);for(let i=0;i<p;i++)for(let j=0;j<p;j++)Hy[i]+=H[i*p+j]*q[j];let b=(ys+dot(q,Hy))/(ys*ys);for(let i=0;i<p;i++)for(let j=0;j<p;j++)H[i*p+j]+=b*s[i]*s[j]-(Hy[i]*s[j]+s[i]*Hy[j])/ys;}else reset();
 t=next;cur=ev;
 }
 kkt=maxabs(cur.grad.map((x,i)=>t[i]<1e-8&&x>0?0:x));
 return {theta:Array.from(t),objective:cur.obj,beta:cur.mu,geometry_beta:cur.geom,gradient:Array.from(cur.grad),kkt,it,fail};
}
const runs=starts.map(opt).sort((a,b)=>a.objective-b.objective),best=runs[0];let gap=runs.length>1?Math.abs(runs[1].objective-best.objective):null,total=sum(best.theta);return{names,...best,shares:Object.fromEntries(names.map((k,i)=>[k,best.theta[i]/total])),startGap:gap,allStarts:runs.map(x=>({objective:x.objective,kkt:x.kkt,it:x.it,fail:x.fail}))};
}
const defs={base:["P","S","F","SF"],guild:["P","S","F","SF","GF"],stableGuild:["P","S","F","SF","G","GF"],lineage:["P","S","F","SF","PF","GenF","FamF"],lineageGuild:["P","S","F","SF","PF","GenF","FamF","GF"],mergeFruit:["P","S","F","SF","FruitF"],mergeLineage:["P","S","F","SF","PF","GenF","FamF","FruitF"],geo_slope:["P","S","F","SF","G","GZ"],geo_resid:["P","S","F","SF","G","GZ","GF"],geo_lineage:["P","S","F","SF","PF","GenF","FamF","G","GZ"],geo_lineage_gf:["P","S","F","SF","PF","GenF","FamF","G","GZ","GF"]};
let out=[];for(let cfg of settings){let cap=cfg.cap===null?Infinity:cfg.cap,rows=input.rows.filter(r=>r.n>=cfg.minimum&&r.forest!==cfg.omit),cnt=new Map();for(let r of rows){let k=r.forest+"|"+r.condition;cnt.set(k,(cnt.get(k)||0)+1)}rows=rows.filter(r=>cnt.get(r.forest+"|"+r.condition)>=2);const D=prep(rows,cap,cfg);let fits={};for(let model of cfg.models){let names=defs[model],s=names.map(k=>({P:2,S:.06,F:.4,SF:.3,GF:.3,G:.2,PF:.1,GenF:.1,FamF:.1,FruitF:.3,GZ:.15}[k])),s2=names.map(k=>({P:.6,S:.2,F:.8,SF:.7,GF:.1,G:.05,PF:.3,GenF:.3,FamF:.2,FruitF:.1,GZ:.05}[k]));fits[model]=fit(D,names,cfg.twoStarts?[s,s2]:[s]);}out.push({cfg,n:D.n,species:new Set(rows.map(r=>r.sp)).size,forests:new Set(rows.map(r=>r.forest)).size,fits})}return out
}
const paths=["prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/guild_forest_reml_inputs.json","prospective/layer_height_alignment/height_envelopes.csv"];const pins=["ecc2d67dc163f7c58f0a183b4926f12aa58b8399","45eb9f4cf4fcf37989a8eb5ac4373f500e0f1401"];const data=paths.map((p,i)=>{let b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex')!==pins[i])throw Error('pin mismatch '+p);return b.toString('utf8')});const input=JSON.parse(data[0]),csv=data[1];const out=[];for(const quality of ['bounded','expanded']){const d=prepGeometry(input,csv,quality,false);out.push({quality,alt:false,geometry:d.geometry,results:analysis(d,[{minimum:5,cap:30,twoStarts:false,fixed:false,models:['stableGuild']},{minimum:5,cap:30,twoStarts:false,fixed:true,models:['stableGuild','geo_slope','geo_resid']}])})}console.log(JSON.stringify(out,null,2));
