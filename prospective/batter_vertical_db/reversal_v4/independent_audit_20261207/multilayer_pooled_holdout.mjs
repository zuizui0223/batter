// Run from repo root: node prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/multilayer_pooled_holdout.mjs
import fs from 'node:fs';
import crypto from 'node:crypto';
const paths=["prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/southern_tables.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_captures.csv","prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/bdffp_2020_complete_rows.csv","prospective/el_vertical_niche_turnover/same_strategy_forest/reported_strategy.csv"], blobs=["2bea0e78993fc2fefaf269cb7d14d02663ec6e2f","a95e516c7bb4d636f90badce91aab150e71ffb05","712c32c404136bc0ae97258c4b80d211a9ba9f32","c318e7d4c4c4c35285f993d8025943d253427739"];
const data=paths.map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex')!==blobs[i])throw Error('source mismatch '+p);return b.toString('utf8')});
function run(csvs) {
const parse=s=>{let [h,...ls]=s.trim().split(/\r?\n/),k=h.split(",");return ls.map(l=>Object.fromEntries(l.split(",").map((v,i)=>[k[i],v])))};
const [south,salto,bd,strats]=csvs.map(parse),S=new Map(strats.filter(x=>x.split_source==="False").map(x=>[x.species,[x.foraging_stratum,x.dphy_plant,x.dphy_vertebrate,x.dphy_invertebrate].join("|")]));
const rows=[], add=(f,p,s,c)=>rows.push({forest:f,panel:f+"|"+p,sp:s,c,n:c.reduce((a,b)=>a+b,0),strategy:S.get(s)||null});
for(const x of south)add(x.forest,"pooled",x.species,[+x.low,+x.middle,+x.high]);
for(const x of salto)add("SaltoMorato","pooled",x.species,[+x.low,+x.middle,+x.high]);
for(const x of bd){if(!["CF","F"].every(h=>["U","LM","UM","SC"].reduce((s,k)=>s+ +x[h+"_"+k],0)===+x[h+"_total"]))continue;for(const h of ["CF","F"])add("BDFFP",h,x.species,[+x[h+"_U"],+x[h+"_LM"]+ +x[h+"_UM"],+x[h+"_SC"]])}
const sum=(a,f)=>a.reduce((s,x)=>s+f(x),0),avg=(a,f)=>sum(a,f)/a.length,group=(a,key)=>{let m=new Map();for(const x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
const X=[[-.5,0,.5],[-1/3,2/3,-1/3]];
const axis=c=>[Math.log((c[2]+.5)/(c[0]+.5)),Math.log(c[1]+.5)-.5*Math.log((c[0]+.5)*(c[2]+.5))];
const diff=(a,b)=>axis(a).map((x,i)=>x-axis(b)[i]);
const lf=[0];for(let i=1;i<=10000;i++)lf[i]=lf[i-1]+Math.log(i);
const choose=(n,k)=>k<0||k>n?-Infinity:lf[n]-lf[k]-lf[n-k];
function logprob(A,C){let l=X[0].map((x,j)=>A*x+C*X[1][j]),m=Math.max(...l),z=m+Math.log(sum(l,x=>Math.exp(x-m)));return l.map(x=>x-z)}
function conditionalNLL(a,b,ac){const T=a.map((x,i)=>x+b[i]),N=sum(a,x=>x),q=X[0].map((x,i)=>ac[0]*x+ac[1]*X[1][i]);let mx=-Infinity,W=0;for(let i=Math.max(0,N-T[1]-T[2]);i<=Math.min(T[0],N);i++)for(let j=Math.max(0,N-i-T[2]);j<=Math.min(T[1],N-i);j++){let k=N-i-j,v=choose(T[0],i)+choose(T[1],j)+choose(T[2],k)+i*q[0]+j*q[1]+k*q[2];if(v>mx){W=W*Math.exp(mx-v)+1;mx=v}else W+=Math.exp(v-mx)}const logObs=a.reduce((s,x,i)=>s+choose(T[i],x)+x*q[i],0);return (mx+Math.log(W)-logObs)/sum(T,x=>x)}
function fit(tr,model,lambda){
const forestWeights=new Map([...group(tr,x=>x.forest)].map(([k,g])=>[k,100/sum(g,x=>Math.min(x.n,30))]));
const D=tr.map(x=>({...x,w:Math.min(x.n,30)*forestWeights.get(x.forest),y:x.c.map(v=>v/x.n),a:0,b:0}));
let coords=[];
for(const [key,g] of group(D,x=>x.panel))for(let ax=0;ax<2;ax++)coords.push({key,kind:"panel",ax,g,v:0,pen:.01});
for(const [key,g] of group(D,x=>x.sp))for(let ax=0;ax<2;ax++)if(model==="both"||model===(ax===0?"position":"shape"))coords.push({key,kind:"species",ax,g,v:0,pen:lambda});
const rowloss=(r,d=0,ax=0)=>-r.w*sum(logprob(r.a+(ax===0?d:0),r.b+(ax===1?d:0)).map((v,i)=>v*r.y[i]),x=>x);
function grad(c){let g=c.pen*c.v,h=c.pen,xx=X[c.ax];for(const r of c.g){let pr=logprob(r.a,r.b).map(Math.exp),mu=sum(pr.map((p,i)=>p*xx[i]),x=>x),target=sum(r.y.map((p,i)=>p*xx[i]),x=>x);g+=r.w*(mu-target);h+=r.w*(sum(pr.map((p,i)=>p*xx[i]*xx[i]),x=>x)-mu*mu)}return [g,h]}
let it=0,maxg=Infinity;for(;it<5000;it++){for(const c of coords){let [g,h]=grad(c);if(Math.abs(g)<1e-9)continue;let d=Math.max(-3,Math.min(3,-g/h)),old=sum(c.g,r=>rowloss(r))+.5*c.pen*c.v*c.v;
for(let back=0;back<30;back++){let z=sum(c.g,r=>rowloss(r,d,c.ax))+.5*c.pen*(c.v+d)**2;if(z<=old+1e-11){c.v+=d;for(const r of c.g)if(c.ax===0)r.a+=d;else r.b+=d;break}d*=.5;}}
maxg=Math.max(...coords.map(c=>Math.abs(grad(c)[0])));if(maxg<1e-7)break;}
let coef=new Map(tr.map(x=>[x.sp,[0,0]]));for(const c of coords)if(c.kind==="species")coef.get(c.key)[c.ax]=c.v;
if(!Number.isFinite(maxg)||maxg>2e-5)throw Error("fit failed "+model+" "+lambda+" "+maxg);
return {coef,it,maxg,obj:sum(D,r=>rowloss(r))+.5*sum(coords,c=>c.pen*c.v*c.v)};
}
function predict(cut,clean,lambda){
let d=rows.filter(x=>x.n>=cut&&x.strategy&&(!clean||x.forest!=="PedrasGrandes")),forests=[...new Set(d.map(x=>x.forest))],preds=[],diagnostics=[];
for(const forest of forests){const tr=d.filter(x=>x.forest!==forest),te=d.filter(x=>x.forest===forest),known=new Set(tr.map(x=>x.sp));let tp=[];for(const [k,g] of group(te.filter(x=>known.has(x.sp)),x=>x.panel+"|"+x.strategy)){g.sort((a,b)=>a.sp.localeCompare(b.sp));for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++)tp.push({a:g[i],b:g[j]})}
if(!tp.length)continue;
for(const model of ["null","position","shape","both"]){let f=fit(tr,model,lambda);diagnostics.push({forest,model,train_rows:tr.length,known_species:known.size,iterations:f.it,max_gradient:f.maxg,objective:f.obj});
for(const {a,b} of tp){let o=diff(a.c,b.c),p=f.coef.get(a.sp).map((x,i)=>x-f.coef.get(b.sp)[i]),es=(o[0]-p[0])**2/2,ec=(o[1]-p[1])**2*2/3;
preds.push({forest,panel:a.panel,key:a.sp+"|"+b.sp,a:a.c,b:b.c,model,obs:o,pred:p,position_sq:es,shape_sq:ec,clr_sq:es+ec,nll:conditionalNLL(a.c,b.c,p),signA:Math.sign(o[0])*Math.sign(p[0])>0?1:0,signC:Math.sign(o[1])*Math.sign(p[1])>0?1:0});}}}
let summary=[];const metrics=["position_sq","shape_sq","clr_sq","nll","signA","signC"];
for(const [key,g] of group(preds,x=>x.forest+"|"+x.model)){let [forest,model]=key.split("|"),byPair=[...group(g,x=>x.key).values()];summary.push({forest,model,pairs:byPair.length,comparisons:g.length,...Object.fromEntries(metrics.map(k=>[k,avg(byPair,v=>avg(v,x=>x[k]))]))})}
return{cut,clean,lambda,trainable_rows:d.length,eligible_pairs:new Set(preds.map(x=>x.key)).size,eligible_pair_panels:preds.filter(x=>x.model==="both").length,summary,aggregate:[...group(summary,x=>x.model)].map(([model,g])=>({model,forests:g.length,pair_forest:sum(g,x=>x.pairs),...Object.fromEntries(metrics.map(k=>[k,avg(g,x=>x[k])]))})),diagnostics,preds};
}
// Test conditional score symmetry under swapping species; conditional probability normalizes in a toy table.
const tol=1e-10, a=[2,1,1],b=[1,2,2],p=[.7,-.4];if(Math.abs(conditionalNLL(a,b,p)-conditionalNLL(b,a,p.map(x=>-x)))>tol)throw Error("swap check failed");
let prob=0,T=[3,3,3];for(let i=0;i<=3;i++)for(let j=0;j<=3;j++){let k=4-i-j;if(k<0||k>3)continue;let a=[i,j,k];prob+=Math.exp(-9*conditionalNLL(a,T.map((x,z)=>x-a[z]),p))}if(Math.abs(prob-1)>tol)throw Error("normalization failed");
const results=[];for(const cut of [5,10])for(const clean of [false,true])for(const lambda of [1,.1,10])results.push(predict(cut,clean,lambda));return{selfcheck:{conditional_swap:true,conditional_normalization:prob},results};
}
console.log(JSON.stringify(run(data),null,2));
