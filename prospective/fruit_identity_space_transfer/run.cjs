const fs=require('fs');
function analyze(use,fruit){
const csv=s=>{let [h,...rows]=s.trim().split(/\r?\n/).map(l=>l.split(",").map(v=>v.replace(/^"|"$/g,"")));return rows.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))};
const sum=a=>a.reduce((s,v)=>s+v,0),avg=a=>sum(a)/a.length,dot=(a,b)=>sum(a.map((x,i)=>x*b[i]));
const plants=csv(fruit).map(r=>({area:+r.Foraging_area,x:["Solanum","Piper","Cecropia"].map(k=>+r[k])})).sort((a,b)=>a.area-b.area);
const animals=[...new Set(csv(use).map(r=>+r.Animal_ID))].sort((a,b)=>a-b),areas=plants.map(r=>r.area),counts=animals.map(()=>areas.map(()=>0)),seen=new Set(),totals=new Map();
for(const r of csv(use)){let i=animals.indexOf(+r.Animal_ID),j=areas.indexOf(+r.area),n=+r.success,N=+r["sample.size"];if(i<0||j<0||seen.has(i+"|"+j)||n<=0||N!==n+(+r.failure)||!Number.isInteger(n)||!Number.isInteger(N)||(totals.has(i)&&totals.get(i)!==N))throw Error("invalid row");seen.add(i+"|"+j);counts[i][j]=n;totals.set(i,N);}
if(animals.length!==10||areas.length!==9||new Set(areas).size!==9||plants.some(p=>p.x.some(x=>!Number.isFinite(x)||x<0))||counts.some((r,i)=>sum(r)!==totals.get(i)))throw Error("invalid support");
const I=animals.map((_,i)=>i),J=areas.map((_,i)=>i),lambda=.1;
function solve(A,b){let m=A.map((r,i)=>[...r,b[i]]);for(let i=0;i<b.length;i++){let k=i;for(let j=i+1;j<b.length;j++)if(Math.abs(m[j][i])>Math.abs(m[k][i]))k=j;[m[i],m[k]]=[m[k],m[i]];let d=m[i][i];if(Math.abs(d)<1e-12)throw Error("singular");m[i]=m[i].map(x=>x/d);for(let j=0;j<b.length;j++)if(j!==i){let d=m[j][i];m[j]=m[j].map((v,k)=>v-d*m[i][k]);}}return m.map(r=>r.at(-1))}
function logsoft(v){let m=Math.max(...v),l=m+Math.log(sum(v.map(x=>Math.exp(x-m))));return v.map(x=>x-l)}
function fit(trainI,trainJ,testJ,kind){
 let raw=plants.map(r=>kind==="T"?[Math.log1p(sum(r.x))]:r.x.map(Math.log1p)),dim=raw[0].length,mu=raw[0].map((_,k)=>avg(trainJ.map(j=>raw[j][k]))),sd=mu.map((m,k)=>Math.sqrt(avg(trainJ.map(j=>(raw[j][k]-m)**2)))),x=raw.map(r=>r.map((v,k)=>sd[k]<1e-12?0:(v-mu[k])/sd[k])),trainX=trainJ.map(j=>x[j]);
 const obs=trainI.filter(i=>sum(trainJ.map(j=>counts[i][j]))>0).map(i=>{let c=trainJ.map(j=>counts[i][j]),n=sum(c);return c.map(v=>v/n)}),y=trainJ.map((_,k)=>avg(obs.map(v=>v[k])));
 function calc(b){let lp=logsoft(trainX.map(v=>dot(v,b))),p=lp.map(Math.exp),ex=b.map((_,k)=>sum(p.map((v,j)=>v*trainX[j][k]))),g=b.map((v,k)=>ex[k]-sum(y.map((v,j)=>v*trainX[j][k]))+lambda*v),H=b.map((_,k)=>b.map((_,l)=>sum(p.map((v,j)=>v*(trainX[j][k]-ex[k])*(trainX[j][l]-ex[l])))+(k===l?lambda:0))),loss=-dot(y,lp)+lambda*dot(b,b)/2;return{g,H,loss}}
 let b=Array(dim).fill(0),it=0;
 for(;it<80;it++){let a=calc(b);if(Math.max(...a.g.map(Math.abs))<1e-9)break;let step=solve(a.H,a.g),s=1;while(s>1e-8&&calc(b.map((v,k)=>v-s*step[k])).loss>a.loss+1e-14)s*=.5;b=b.map((v,k)=>v-s*step[k]);}
 let grad=Math.max(...calc(b).g.map(Math.abs));if(grad>=1e-9)throw Error("nonconvergence "+grad);
 return {lp:logsoft(testJ.map(j=>dot(x[j],b))),beta:b,grad,train_animals:obs.length};
}
let scores=[],excluded=[],single=[],maxGrad=0;
function score(i,j,lp){let c=j.map(k=>counts[i][k]),n=sum(c);return -dot(c,lp)/n}
for(let i of I){let tr=I.filter(k=>k!==i),T=fit(tr,J,J,"T"),G=fit(tr,J,J,"G"),ap=J.map(j=>.9*avg(tr.map(k=>counts[k][j]/sum(counts[k])))+.1/J.length);maxGrad=Math.max(maxGrad,T.grad,G.grad);single.push({animal:animals[i],n:sum(counts[i]),U:Math.log(J.length),T:score(i,J,T.lp),G:score(i,J,G.lp),A:score(i,J,ap.map(Math.log)),T_beta:T.beta,G_beta:G.beta});for(let a=0;a<J.length;a++)for(let b=a+1;b<J.length;b++){let test=[a,b],train=J.filter(k=>!test.includes(k)),n=sum(test.map(j=>counts[i][j])),trainCount=tr.filter(k=>sum(train.map(j=>counts[k][j]))>0).length,base={animal:animals[i],area1:areas[a],area2:areas[b],n,train_animals:trainCount};if(n===0||trainCount<5){excluded.push({...base,reason:n===0?"no_test_visits":"train_support"});continue}let T=fit(tr,train,test,"T"),G=fit(tr,train,test,"G");maxGrad=Math.max(maxGrad,T.grad,G.grad);scores.push({...base,U:Math.log(2),T:score(i,test,T.lp),G:score(i,test,G.lp),T_p1:Math.exp(T.lp[0]),G_p1:Math.exp(G.lp[0]),count1:counts[i][a],count2:counts[i][b]});}}
function summarize(rows,key){let keys=[...new Set(rows.map(key))],group=keys.map(k=>{let g=rows.filter(r=>key(r)===k);let o={key:k,n:g.length};for(let m of ["U","T","G"])o[m]=avg(g.map(r=>r[m]));o.gain=o.T-o.G;return o});return{groups:group,mean:Object.fromEntries(["U","T","G","gain"].map(k=>[k,avg(group.map(r=>r[k]))]))}}
let primary=summarize(scores,r=>r.animal),pair=summarize(scores,r=>r.area1+"-"+r.area2),omit=areas.map(a=>({area:a,...summarize(scores.filter(r=>r.area1!==a&&r.area2!==a),r=>r.animal).mean})),singleMean=Object.fromEntries(["U","T","G","A"].map(k=>[k,avg(single.map(r=>r[k]))]));
let wins=primary.groups.filter(r=>r.gain>0).length,gate=primary.mean.G<primary.mean.T&&primary.mean.G<primary.mean.U&&wins>=7&&omit.every(r=>r.gain>0)&&singleMean.G<singleMean.T;
return {source:{animals,areas,rows:seen.size,records:sum(counts.flat()),counts,plants},primary,area_pair:pair,omit_area:omit,held_individual:{mean:singleMean,rows:single},eligible:scores.length,excluded,all_combinations:scores.length+excluded.length,wins,gate,maxGrad,scores};
}
const [a,b,out]=process.argv.slice(2);if(!a||!b||!out)throw Error('node run.cjs use.csv density.csv output.json');fs.writeFileSync(out,JSON.stringify(analyze(fs.readFileSync(a,'utf8'),fs.readFileSync(b,'utf8')),null,2)+'\n',{flag:'wx'});
