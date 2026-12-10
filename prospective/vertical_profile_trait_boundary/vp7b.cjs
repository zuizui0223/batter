// node vp7b.cjs VP7_INPUT.json > VP7B_RESULT.json
function run(inp){
 const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,dot=(a,b)=>sum(a.map((x,i)=>x*b[i]));let checks=0,maxerror=0;
 const ok=(x,m)=>{checks++;if(!x)throw Error(m)},near=(a,b,m)=>{let e=Math.abs(a-b);maxerror=Math.max(maxerror,e);ok(Number.isFinite(e)&&e<1e-9,m+" "+e)};
 const configs={M:["mass"],MA:["mass","AR"],MP:["mass","PF"],MAP:["mass","AR","PF"]};
 function panel(src,setting){let isE=src==="Europe",h=setting.h??.5,rows=(isE?inp.E:inp.T).flatMap(r=>{let t=r.traits.filter(z=>["mass","AR","PF"].every(k=>Number.isFinite(z.f?.[k])));if(!t.length)return [];for(let u of t)for(let k of ["mass","AR","PF"])near(u.f[k],t[0].f[k],"trait identity");
   let total=sum(r.counts);if(total<(isE?10:setting.tCut??10)||(isE&&!r.spaced))return [];
   let upper=r.counts.at(-1),lower=isE&&setting.full?sum(r.counts.slice(0,-1)):r.counts[0];if(isE&&upper+lower<5)return [];
   return [{species:r.species,genus:r.species.split("_")[0],upper,lower,total,y:Math.log((upper+h)/(lower+h*(isE&&setting.full?4:1))),mass:t[0].f.mass,AR:t[0].f.AR,PF:t[0].f.PF}];
 });
 let n=rows.length;for(let k of ["mass","AR","PF"]){let a=rows.map(r=>(k==="PF"?-1:1)*r[k]);rows.forEach((r,i)=>{r["r_"+k]=(a.filter(x=>x<a[i]).length+(a.filter(x=>x===a[i]).length-1)/2)/(n-1)})}
 return rows;
 }
 function pairs(rows,keys){let p=[];for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++)p.push({i,j,a:rows[i].species,b:rows[j].species,ga:rows[i].genus,gb:rows[j].genus,x:keys.map(k=>rows[i]["r_"+k]-rows[j]["r_"+k]),y:rows[i].y-rows[j].y});return p}
 function solve(A,b){let n=b.length,M=A.map((r,i)=>[...r,b[i]]);for(let k=0;k<n;k++){let i=k;for(let j=k+1;j<n;j++)if(Math.abs(M[j][k])>Math.abs(M[i][k]))i=j;[M[i],M[k]]=[M[k],M[i]];ok(Math.abs(M[k][k])>1e-12,"matrix invertible");let v=M[k][k];M[k]=M[k].map(x=>x/v);for(let j=0;j<n;j++)if(j!==k){let z=M[j][k];M[j]=M[j].map((x,l)=>x-z*M[k][l])}}
 let x=M.map(r=>r[n]);for(let i=0;i<n;i++)near(dot(A[i],x),b[i],"linear solve");return x}
 function fit(rows,keys){let p=pairs(rows,keys),n=p.length,k=keys.length,A=Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>mean(p.map(z=>z.x[i]*z.x[j]))+(i===j?.1:0))),b=keys.map((_,i)=>mean(p.map(z=>z.x[i]*z.y))),beta=solve(A,b),bounds=null;
 if(keys.includes("PF")){
 let ind=keys.indexOf("PF"),e=keys.map((_,i)=>+(i===ind)),l=solve(A,e),weights=rows.map(()=>0);
 for(let z of p){let q=dot(l,z.x)/n;weights[z.i]+=q;weights[z.j]-=q}
 near(dot(weights,rows.map(r=>r.y)),beta[ind],"weight identity");near(sum(weights),0,"weights sum");
 const L=sum(weights.map(Math.abs)),intervals=[1,1.5,2,3,4].map(K=>{let h=Math.log(K),lo=beta[ind]-h*L,hi=beta[ind]+h*L;let witness=sg=>{let yy=rows.map((r,i)=>r.y+sg*h*Math.sign(weights[i]));let bb=keys.map((_,i)=>mean(p.map(z=>z.x[i]*(yy[z.i]-yy[z.j]))));return solve(A,bb)[ind]};near(witness(-1),lo,"lower witness");near(witness(1),hi,"upper witness");return {K,lo,hi}});
 bounds={coefficient:beta[ind],weights:rows.map((r,i)=>({species:r.species,w:weights[i]})),L,intervals};
 }
 return {keys,A,b,beta,bounds};
 }
 function score(rows,keys,fit){let pp=pairs(rows,keys);return pp.map(z=>({...z,pred:dot(z.x,fit.beta)}))}
 function evals(rows){return {n:rows.length,zero:mean(rows.map(r=>r.y*r.y)),mse:mean(rows.map(r=>(r.y-r.pred)**2))}}
 const settings=[{name:"primary"},{name:"h025",h:.25},{name:"h1",h:1},{name:"forestLower",full:true},{name:"t100",tCut:100}];let arms=[];
 for(let s of settings){let panels={Europe:panel("Europe",s),Guiana:panel("Guiana",s)},res={};
 for(let target of Object.keys(panels)){let train=target==="Europe"?"Guiana":"Europe",tr=panels[train],te=panels[target];if([tr,te].some(r=>r.length<4||new Set(r.map(x=>x.genus)).size<3)){res[target]={status:"SUPPORT_STOP"};continue}
 let models={};for(let [name,keys] of Object.entries(configs)){let f=fit(tr,keys),rows=score(te,keys,f);models[name]={fit:f,rows,metrics:evals(rows)}}
 let contrasts={};for(let [a,b] of [["M","MP"],["MA","MAP"]]){let A=models[a],B=models[b];const gain=(aa,bb)=>{let x=evals(aa).mse,y=evals(bb).mse;return {base:x,add:y,gain:x-y,relative:1-y/x}};let g=gain(A.rows,B.rows),loo=[...new Set(te.map(x=>x.genus))].map(genus=>({genus,...gain(A.rows.filter(r=>r.ga!==genus&&r.gb!==genus),B.rows.filter(r=>r.ga!==genus&&r.gb!==genus))}));contrasts[a+"_to_"+b]={...g,loo}}
 res[target]={status:"EXECUTED",train,models,contrasts};
 }arms.push({setting:s,panels,res});
 }
 return {version:"VP7B",checks,maxerror,arms};
}
if(require.main===module)console.log(JSON.stringify(run(JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8')))));module.exports=run;
