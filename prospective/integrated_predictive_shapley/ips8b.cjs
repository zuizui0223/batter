function run(table){
 const h=table[2];if(h.join("|")!=="Indiv|Spp|Bckg|Scent|Trial1|Trial2")throw Error("header");
 const rows=[],seen=new Set();let summaryRows=0;
 for(const r of table.slice(3)){if(r[0]==null&&r.slice(1,4).every(x=>x==null)){summaryRows++;continue;}const [id,s,b,c,t1,t2]=r;if(!/^[A-L]$/.test(id)||!["cau","geo"].includes(s)||!["Simple","Complex"].includes(b)||!["Banana","Sulfur"].includes(c)||![t1,t2].every(x=>Number.isInteger(x)&&x>=0&&x<=20))throw Error("source row");const key=id+"|"+b;if(seen.has(key))throw Error("duplicate");seen.add(key);[t1,t2].forEach((k,i)=>rows.push({id,s,b,c,t:i+1,k,n:20}));}
 const ids=[...new Set(rows.map(r=>r.id))].sort();if(ids.length!==12||rows.length!==48||summaryRows!==1)throw Error("size");
 const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
 const total=a=>a.reduce((s,r)=>s+r.k,0),rate=a=>total(a)/(20*a.length),pPool=a=>{if(!a.length)throw Error("empty support");return(total(a)+.5)/(20*a.length+1)};
 const people=ids.map(id=>{const a=rows.filter(r=>r.id===id);if(a.length!==4||new Set(a.map(r=>r.s)).size!==1||new Set(a.map(r=>r.c)).size!==1)throw Error("pair");return{id,s:a[0].s,c:a[0].c,simple:rate(a.filter(r=>r.b==="Simple")),complex:rate(a.filter(r=>r.b==="Complex")),d:rate(a.filter(r=>r.b==="Complex"))-rate(a.filter(r=>r.b==="Simple"))};});
 const strata=["cau","geo"].flatMap(s=>["Banana","Sulfur"].map(c=>people.filter(r=>r.s===s&&r.c===c)));if(strata.some(x=>x.length!==3))throw Error("strata");
 const describe=a=>({n:a.length,simple:mean(a.map(r=>r.simple)),complex:mean(a.map(r=>r.complex)),change:mean(a.map(r=>r.d)),positive:a.filter(r=>r.d>1e-12).length,negative:a.filter(r=>r.d< -1e-12).length});
 const desc={all:describe(people),bySpecies:Object.fromEntries(["cau","geo"].map(s=>[s,describe(people.filter(r=>r.s===s))])),byScent:Object.fromEntries(["Banana","Sulfur"].map(c=>[c,describe(people.filter(r=>r.c===c))])),byTrial:Object.fromEntries([1,2].map(t=>[t,{simple:rate(rows.filter(r=>r.t===t&&r.b==="Simple")),complex:rate(rows.filter(r=>r.t===t&&r.b==="Complex"))}]))};
 let flips=0;const obs=Math.abs(desc.all.change);
 for(let mask=0;mask<4096;mask++){let a=mean(people.map((r,i)=>r.d*(mask&(1<<i)?1:-1)));if(Math.abs(a)>=obs-1e-12)flips++;}
 let rng=81702;function rand(){rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng/4294967296;}
 const boot={all:[],speciesDifference:[],scentDifference:[]};
 for(let i=0;i<10000;i++){const a=strata.flatMap(g=>g.map(()=>g[Math.floor(rand()*g.length)]));boot.all.push(mean(a.map(r=>r.d)));boot.speciesDifference.push(mean(a.filter(r=>r.s==="geo").map(r=>r.d))-mean(a.filter(r=>r.s==="cau").map(r=>r.d)));boot.scentDifference.push(mean(a.filter(r=>r.c==="Sulfur").map(r=>r.d))-mean(a.filter(r=>r.c==="Banana").map(r=>r.d)));}
 const quant=(a,q)=>{a.sort((x,y)=>x-y);let i=(a.length-1)*q,k=Math.floor(i);return a[k]+(i-k)*(a[Math.min(k+1,a.length-1)]-a[k]);};
 const descStats={...desc,paired_sign_flip:{n:4096,as_extreme:flips,reference_fraction:flips/4096},bootstrap:Object.fromEntries(Object.entries(boot).map(([k,v])=>[k,[quant(v,.025),quant(v,.975)]])),seed:81702};
 const ce=(r,p)=>-(r.k*Math.log(p)+(20-r.k)*Math.log1p(-p))/20;
 const specs={N:[],I:[],S:["s"],B:["b"],C:["c"],BC:["b","c"],BS:["b","s"]};
 const poolPred=(r,a,m)=>m==="N"?.5:pPool(a.filter(x=>specs[m].every(k=>x[k]===r[k])));
 function ledger(train,test,models){return test.map(r=>({...r,p:Object.fromEntries(models.map(m=>[m,poolPred(r,train,m)]))}));}
 const all=ids.flatMap(id=>ledger(rows.filter(r=>r.id!==id),rows.filter(r=>r.id===id),Object.keys(specs)));
 function aggregate(a,models){const names=[...new Set(a.map(r=>r.id))],by=names.map(id=>({id,s:a.find(r=>r.id===id).s,c:a.find(r=>r.id===id).c,ce:Object.fromEntries(models.map(m=>[m,mean(a.filter(r=>r.id===id).map(r=>ce(r,r.p[m])))]))}));return{ce:Object.fromEntries(models.map(m=>[m,mean(by.map(r=>r.ce[m]))])),by};}
 function contrast(a,x,y){const d=a.by.map(r=>({...r,g:r.ce[x]-r.ce[y]})),g=mean(d.map(r=>r.g));const bySpecies=Object.fromEntries(["cau","geo"].map(s=>{let v=d.filter(r=>r.s===s);return[s,v.length?mean(v.map(r=>r.g)):null]}));const deletion=d.map(r=>({id:r.id,gain:mean(d.filter(x=>x.id!==r.id).map(x=>x.g))}));return{gain:g,positive:d.filter(r=>r.g>0).length,n:d.length,bySpecies,deleteMin:Math.min(...deletion.map(x=>x.gain)),deleteMax:Math.max(...deletion.map(x=>x.gain)),passes:g>0&&d.filter(r=>r.g>0).length>d.length/2&&Object.values(bySpecies).every(x=>x!==null&&x>0)&&deletion.every(x=>x.gain>0)};}
 const pooled=aggregate(all,Object.keys(specs));pooled.contrasts=Object.fromEntries([["I","B"],["I","S"],["B","BC"],["B","BS"]].map(([a,b])=>[a+"->"+b,contrast(pooled,a,b)]));
 const transfer={};for(const s of ["cau","geo"]){const a=rows.filter(r=>r.s===s),b=rows.filter(r=>r.s!==s),names=["N","I","B","C","BC"],l=ledger(a,b,names),v=aggregate(l,names);v.contrasts={"I->B":contrast(v,"I","B"),"B->BC":contrast(v,"B","BC")};transfer[s]={train:s,test:b[0].s,...v,ledger:l};}
 const models={I:[],B:["B"],S:["S"],BSadd:["B","S"],BCadd:["B","C"],BCint:["B","C","BC"],BSint:["B","S","BS"],joint:["B","C","S","BC","BS"],jointT:["B","C","S","BC","BS","T"]};
 function x(r,features){const B=r.b==="Complex"?1:-1,S=r.s==="geo"?1:-1,C=r.c==="Sulfur"?1:-1,T=r.t===2?1:-1,z={B,S,C,T,BC:B*C,BS:B*S};return[1,...features.map(k=>z[k])];}
 const sigmoid=z=>z>=0?1/(1+Math.exp(-z)):Math.exp(z)/(1+Math.exp(z));
 const softplus=z=>Math.max(z,0)+Math.log1p(Math.exp(-Math.abs(z)));
 function solve(A,b){A=A.map((r,i)=>[...r,b[i]]);for(let k=0;k<b.length;k++){let j=k;for(let i=k+1;i<b.length;i++)if(Math.abs(A[i][k])>Math.abs(A[j][k]))j=i;[A[k],A[j]]=[A[j],A[k]];if(Math.abs(A[k][k])<1e-15)throw Error("singular");for(let i=k+1;i<b.length;i++){let v=A[i][k]/A[k][k];for(let l=k;l<=b.length;l++)A[i][l]-=v*A[k][l];}}let y=Array(b.length).fill(0);for(let i=b.length-1;i>=0;i--){let v=A[i][b.length];for(let j=i+1;j<b.length;j++)v-=A[i][j]*y[j];y[i]=v/A[i][i];}return y;}
 let maxGradient=0,fitCount=0;
 function fit(a,features,lam){const X=a.map(r=>x(r,features)),y=a.map(r=>r.k/20),p=features.length+1;let b=Array(p).fill(0);
 function evalAt(b){let val=0,g=Array(p).fill(0),H=Array.from({length:p},()=>Array(p).fill(0));for(let i=0;i<X.length;i++){let z=X[i].reduce((s,v,j)=>s+v*b[j],0),q=sigmoid(z);val+=(softplus(z)-y[i]*z)/X.length;for(let j=0;j<p;j++){g[j]+=(q-y[i])*X[i][j]/X.length;for(let k=0;k<p;k++)H[j][k]+=q*(1-q)*X[i][j]*X[i][k]/X.length;}}for(let j=1;j<p;j++){val+=lam*b[j]*b[j]/2;g[j]+=lam*b[j];H[j][j]+=lam;}return{val,g,H};}
 let v=evalAt(b);
 for(let i=0;i<100&&Math.max(...v.g.map(Math.abs))>1e-10;i++){let d=solve(v.H,v.g),t=1;for(let k=0;k<50;k++){let nb=b.map((x,j)=>x-t*d[j]),nv=evalAt(nb);if(nv.val<=v.val+1e-14){b=nb;v=nv;break;}t/=2;}}
 let err=Math.max(...v.g.map(Math.abs));if(err>1e-8)throw Error("gradient "+err);maxGradient=Math.max(maxGradient,err);fitCount++;return{b,err,predict:r=>sigmoid(x(r,features).reduce((s,v,j)=>s+v*b[j],0))};}
 const ridge={};for(const lam of [.01,.1,1]){const l=[],coeff=[];for(const id of ids){const a=rows.filter(r=>r.id!==id),test=rows.filter(r=>r.id===id),fs=Object.fromEntries(Object.entries(models).map(([m,f])=>[m,fit(a,f,lam)]));coeff.push({id,coeff:Object.fromEntries(Object.entries(fs).map(([m,v])=>[m,v.b]))});l.push(...test.map(r=>({...r,p:Object.fromEntries(Object.entries(fs).map(([m,f])=>[m,f.predict(r)]))})));}let v=aggregate(l,Object.keys(models));v.contrasts=Object.fromEntries([["I","B"],["I","S"],["B","BSadd"],["BCadd","BCint"],["BSadd","BSint"],["B","BCint"],["BCint","joint"],["joint","jointT"]].map(([a,b])=>[a+"->"+b,contrast(v,a,b)]));ridge[lam]={...v,coeff,ledger:l};}
 return{source_rows:rows.length,individuals:ids.length,choice_total:rows.length*20,summaryRows,desc:descStats,pooled:{...pooled,ledger:all},transfer,ridge,fitCount,maxGradient};
}
if(require.main===module){const fs=require("fs");let a=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));fs.writeFileSync(process.argv[3],JSON.stringify(run(a.sheets[0].table),null,2));}
module.exports=run;
