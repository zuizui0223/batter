const {execFileSync}=require('child_process'),crypto=require('crypto');
const sources=[{"ref":"272c0e59a22dc6b88814eb9272a888fdd3a32b83","path":"manuscripts/forest_structure_resources/ABSOLUTE_EFFORT_INTAKE_20261211.json","blob":"ea06d4943f37823a8fcc80249cd897ece8310cb4"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_INPUT_20261205.json","blob":"5de1ad8d9c84116a60469168f30d7e85d203c71d"}];
const run=function run(src){
const A=JSON.parse(src[0]),J=JSON.parse(src[1]),sum=a=>a.reduce((s,v)=>s+v,0),mean=a=>a.length?sum(a)/a.length:null,unique=a=>[...new Set(a)],group=(a,k)=>{let m=new Map;for(let r of a){let v=k(r);if(!m.has(v))m.set(v,[]);m.get(v).push(r)}return m},assert=(v,m)=>{if(!v)throw Error(m)},gen=s=>s.split("_")[0],dot=(a,b)=>sum(a.map((v,i)=>v*b[i]));
let audit={fits:0,normal_max:0,kernel_max:0,leak_checks:0,effort_invariance_checks:0,effort_max:0,weight_checks:0,stopped:0};
function chol(A){let L=A.map(r=>r.map(()=>0));for(let i=0;i<A.length;i++)for(let j=0;j<=i;j++){let s=A[i][j];for(let k=0;k<j;k++)s-=L[i][k]*L[j][k];assert(i!==j||s>1e-12,"matrix not PD");L[i][j]=i===j?Math.sqrt(s):s/L[j][j]}return L}
function solve(L,b){let y=b.map(()=>0),x=b.map(()=>0);for(let i=0;i<b.length;i++){let v=b[i];for(let j=0;j<i;j++)v-=L[i][j]*y[j];y[i]=v/L[i][i]}for(let i=b.length-1;i>=0;i--){let v=y[i];for(let j=i+1;j<b.length;j++)v-=L[j][i]*x[j];x[i]=v/L[i][i]}return x}
let sp=J.traits.map(t=>t.species),K=sp.map((s,i)=>sp.map((v,j)=>J.K_triangle[Math.max(i,j)][Math.min(i,j)])),L=chol(K),P=new Map(sp.map((s,i)=>[s,L[i]])),T=new Map(J.traits.map(t=>[t.species,[Math.log(t.FL),Math.log(t.AR),Math.log(t.PF),Math.log(t.LD3/t.FL),Math.log(t.LD5/t.FL)]]));
for(let i=0;i<sp.length;i++)for(let j=0;j<sp.length;j++)audit.kernel_max=Math.max(audit.kernel_max,Math.abs(dot(L[i],L[j])-K[i][j]));
assert(audit.kernel_max<1e-10,"kernel");
function obs(r,a,e=r.e){let l=(r.low+a)/(e[0]/1000),h=(r.high+a)/(e[1]/1000);return [Math.log(l+h),Math.log(h/l)]}
function pairRows(rows){return [...group(rows,r=>r.panel)].flatMap(([panel,g])=>{g=g.slice().sort((a,b)=>a.species.localeCompare(b.species));assert(unique(g.map(r=>r.species)).length===g.length,"duplicate species");let z=[];for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){let a=g[i],b=g[j];assert(a.forest===b.forest&&a.e[0]===b.e[0]&&a.e[1]===b.e[1],"panel mismatch");z.push({forest:a.forest,panel,a:a.species,b:b.species,y:a.y.map((v,k)=>v-b.y[k])})}return z})}
function support(a){let spp=unique(a.flatMap(r=>[r.a,r.b])),fs=unique(a.map(r=>r.forest));return {forests:fs.length,taxa:spp.length,genera:unique(spp.map(gen)).length,pairs:a.length,ok:fs.length>=5&&spp.length>=8&&unique(spp.map(gen)).length>=5&&a.length>=20}}
function fit(train,models){
let su=support(train);if(!su.ok){audit.stopped++;return null;}
let spp=unique(train.flatMap(r=>[r.a,r.b])).sort(),idx=new Map(spp.map((s,i)=>[s,i])),useT=models.some(m=>m==="T"||m==="PT"),ts=useT?T.get(spp[0]).map((_,k)=>{let v=spp.map(s=>T.get(s)[k]),m=mean(v),sd=Math.sqrt(mean(v.map(x=>(x-m)**2)));return[m,sd>1e-12?sd:1]}):null;
let w=new Map;for(let g of group(train,r=>r.forest).values()){let h=group(g,r=>r.panel);for(let v of h.values())for(let r of v)w.set(r,1/(h.size*v.length))}
assert(Math.abs(sum([...w.values()])-su.forests)<1e-9,"weights");audit.weight_checks++;
function vec(s,m){if(m==="S"){let v=spp.map(()=>0);if(idx.has(s))v[idx.get(s)]=1;return v}let t=m.includes("T")?T.get(s).map((v,k)=>(v-ts[k][0])/ts[k][1]):[];return [...(m.includes("P")?P.get(s):[]),...t]}
function x(r,m){let a=vec(r.a,m),b=vec(r.b,m);return a.map((v,i)=>v-b[i])}
let betas={};for(let m of models.filter(m=>m!=="B")){let n=x(train[0],m).length,mat=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j))),v=[Array(n).fill(0),Array(n).fill(0)];for(let r of train){let f=x(r,m),ww=w.get(r);for(let i=0;i<n;i++){for(let j=0;j<n;j++)mat[i][j]+=ww*f[i]*f[j];for(let k=0;k<2;k++)v[k][i]+=ww*f[i]*r.y[k]}}
let L=chol(mat);betas[m]=v.map(b=>solve(L,b));for(let k=0;k<2;k++)for(let i=0;i<n;i++)audit.normal_max=Math.max(audit.normal_max,Math.abs(dot(mat[i],betas[m][k])-v[k][i]));audit.fits++;}
return {support:su,predict:r=>Object.fromEntries(models.map(m=>[m,m==="B"?[0,0]:betas[m].map(b=>dot(b,x(r,m)))]))};
}
function score(ledger,models){if(!ledger.length)return{forests:0,taxa:0,pairs:0,models:{},contrasts:{},by_forest:[]};
const metrics=(r,m,k)=>{let y=r.y[k],p=r.pred[m][k];return [(y-p)**2,Math.abs(y-p),Math.abs(y)<1e-10||Math.abs(p)<1e-10?.5:+(y*p>0)]};
const avgRows=arr=>[0,1,2].map(k=>mean(arr.map(v=>v[k])));
let by=[...group(ledger,r=>r.forest)].map(([forest,rows])=>({forest,panels:unique(rows.map(r=>r.panel)).length,pairs:rows.length,models:Object.fromEntries(models.map(m=>[m,[0,1].map(k=>avgRows([...group(rows,r=>r.panel).values()].map(g=>avgRows(g.map(r=>metrics(r,m,k))))))]))}));
let ms=Object.fromEntries(models.map(m=>[m,[0,1].map(k=>avgRows(by.map(b=>b.models[m][k])))]));
let comparisons=[...models.filter(m=>m!=="B").map(m=>["B",m]),...(models.includes("PT")?[["P","PT"],["T","PT"]]:[])],cs={};
for(let [a,b] of comparisons)cs[a+"_"+b]=[0,1].map(k=>{let d=by.map(f=>f.models[a][k][0]-f.models[b][k][0]);let gain=mean(d),wins=d.filter(x=>x>1e-10).length,min_omit=d.length>1?Math.min(...d.map((_,i)=>mean(d.filter((x,j)=>i!==j)))):null;return{gain,relative:gain/ms[a][k][0],wins,min_omit}});
let taxa=unique(ledger.flatMap(r=>[r.a,r.b])).length;return{forests:by.length,panels:unique(ledger.map(r=>r.panel)).length,taxa,pairs:ledger.length,broad_support:by.length>=5&&taxa>=10&&ledger.length>=20,models:ms,contrasts:cs,by_forest:by};
}
function arm(rows,models,strict){
let pairs=pairRows(rows),ledger=[],stops=[],targetCount=0,trainSupport=[];
for(let [f,testRows] of group(rows,r=>r.forest)){let train=pairs.filter(r=>r.forest!==f);let donor=group(rows.filter(r=>r.forest!==f),r=>r.species);
let eligible=strict?testRows:testRows.filter(r=>unique((donor.get(r.species)??[]).map(x=>x.forest)).length>=2);
eligible=eligible.filter(r=>group(eligible,x=>x.panel).get(r.panel).length>=3);let tar=pairRows(eligible);targetCount+=tar.length;
let cache=new Map;
for(let r of tar){let gs=strict?unique([gen(r.a),gen(r.b)]).sort():[],key=gs.join("|");
if(!cache.has(key)){let tr=train.filter(x=>!gs.includes(gen(x.a))&&!gs.includes(gen(x.b)));assert(tr.every(x=>x.forest!==f&&!gs.includes(gen(x.a))&&!gs.includes(gen(x.b))),"leak");audit.leak_checks+=tr.length;let su=support(tr);let fit0=fit(tr,models);cache.set(key,{fit:fit0,su});trainSupport.push({forest:f,genera_omitted:gs,...su});}
let x=cache.get(key);if(!x.fit){stops.push({...r,support:x.su});continue}
ledger.push({...r,pred:x.fit.predict(r)});
}
}return{target_pairs:targetCount,summary:score(ledger,models),ledger,stops,trainSupport};
}
let results={};for(let [id,cut,a] of [["primary",5,.5],["count10",10,.5],["pseudo025",5,.25],["pseudo1",5,1]]){
let rows=A.rows.filter(r=>r.low+r.high>=cut).map(r=>({...r,y:obs(r,a)}));
for(let g of group(rows,r=>r.panel).values()){let ref=g[0];for(let r of g){let a1=obs(r,a,r.e.map(x=>1.25*x)),b1=obs(ref,a,ref.e.map(x=>1.25*x));let err=Math.max(Math.abs(a1[1]-r.y[1]),Math.abs((a1[0]-b1[0])-(r.y[0]-ref.y[0])));audit.effort_invariance_checks+=2;audit.effort_max=Math.max(audit.effort_max,err);assert(err<1e-10,"effort invariance")}}
let complete=rows.filter(r=>T.has(r.species)),environment=complete.filter(r=>J.sites.some(s=>s.forest===r.forest));let eRows=environment.filter(r=>group(environment,x=>x.panel).get(r.panel).length>=3);let envForests=unique(eRows.map(r=>r.forest)),env={forests:envForests,rows:eRows.length,panels:unique(eRows.map(r=>r.panel)).length,potential_held_forests:envForests.filter(f=>unique(eRows.filter(r=>r.forest!==f).map(r=>r.forest)).length>=5).length,gate:envForests.length>=6,status:"No contemporaneous structure measurements; only broad forest labels. No moderator fit."};
let panels=[...group(rows,r=>r.panel)].map(([panel,g])=>({panel,forest:g[0].forest,n:g.length,mean_logI:mean(g.map(r=>r.y[0])),mean_q:mean(g.map(r=>1/(1+Math.exp(-r.y[1]))))}));
results[id]={cut,pseudo:a,all_census:{rows:rows.length,taxa:unique(rows.map(r=>r.species)).length},complete_census:{rows:complete.length,taxa:unique(complete.map(r=>r.species)).length},panels,environment:env,known_all:arm(rows,["B","S"],false),known_traits:arm(complete,["B","S","P","T","PT"],false),strict_traits:arm(complete,["B","P","T","PT"],true)};
}
assert(audit.normal_max<1e-8,"normal residual");
return {audit,metric_order:["MSE","MAE","rank_agreement"],axes:["log capture-intensity sum","effort-adjusted upper log odds"],results,limits:"All targets are relative within-panel contrasts on observed positive-count roster. Absolute rate levels, causal forest/resource effects, phylogenetic variance components and true height not identified; no independent ecological p values."};
};
const src=sources.map(s=>{const b=execFileSync('git',['show',s.ref+':'+s.path],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s.blob)throw Error('pin');return b.toString('utf8')});console.log(JSON.stringify({...run(src),sources},null,2));
