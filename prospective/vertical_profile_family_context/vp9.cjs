// node vp9.cjs VP9_INPUT.json > VP9_RESULT.json
function run(input){
 const sum=a=>a.reduce((s,x)=>s+x,0),avg=a=>a.length?sum(a)/a.length:null,dot=(a,b)=>sum(a.map((x,i)=>x*b[i])),sign=x=>Math.abs(x)<1e-10?0:Math.sign(x),group=(a,f)=>Object.values(Object.groupBy(a,f));let checks=0,maxError=0;
 const ok=(b,m)=>{checks++;if(!b)throw Error(m)},near=(a,b,m)=>{let e=Math.abs(a-b);maxError=Math.max(maxError,e);ok(Number.isFinite(e)&&e<1e-8,m+" "+e)};
 const T=new Map(input.roemer.filter(x=>x.family==="Vespertilionidae").map(x=>[x.species,x]));
 const rowOK=r=>r.periods.filter((_,i)=>i%2===0).reduce((a,b)=>a+b,0)===r.overall[0]&&r.periods.filter((_,i)=>i%2===1).reduce((a,b)=>a+b,0)===r.overall[1]&&sum(r.overall.slice(0,2))===r.overall[2];
 const actualMargins=Array.from({length:9},(_,i)=>sum(input.table.map(r=>i<6?r.periods[i]:r.overall[i-6]))),marginDiff=actualMargins.map((v,i)=>v-input.printedMargins[i]);
 const census={rows:input.table.length,actualMargins,printedMargins:input.printedMargins,marginDiff,rowFailures:input.table.filter(r=>!rowOK(r)).map(r=>r.species),actualPeriodTotals:[0,2,4].map(i=>actualMargins[i]+actualMargins[i+1]),printedPeriodTotals:input.printedPeriodTotals};
 function attach(s,l,u,eL,eU,h,total,extra={}){let t=T.get(s);if(!t||eL<=0||eU<=0)return null;ok([l,u].every(x=>Number.isInteger(x)&&x>=0),"counts");return {species:s,genus:t.genus,l,u,eL,eU,total,y:Math.log((u+h)/eU)-Math.log((l+h)/eL),p:(u+h)/eU/((u+h)/eU+(l+h)/eL),mass:t.mass,ARI:t.ARI,PF:t.PF,...extra}}
 function panels(s){let h=s.h??.5,cut=s.cut??10,ep=5, out={Austria:[],Germany_above:[],Germany_inside:[],Belarus_closed:[],Belarus_gap:[]};
 for(let r of input.table){if(!r.single||!rowOK(r)||r.overall[2]<cut||r.overall[2]<ep)continue;let z=attach(r.species,r.overall[0],r.overall[1],1,1,h,r.overall[2]);if(z)out.Austria.push(z)}
 for(let r of input.E){let name=input.alias[r.species]?.accepted??r.species,total=sum(r.counts);if(!r.spaced||total<cut||r.counts[0]+r.counts[4]<ep)continue;let z=attach(name,r.counts[0],r.counts[4],1,1,h,total);if(z){out.Germany_above.push(z);if(r.counts[0]+r.counts[3]>=ep){let q=attach(name,r.counts[0],r.counts[3],1,1,h,total);if(q)out.Germany_inside.push(q)}}}
 for(let r of input.Belarus)for(let i=0;i<2;i++){let c=r.counts[i],e=r.effort[i];if(sum(c)<cut||c[0]+c[2]<ep)continue;let z=attach(r.species,c[0],c[2],e[0],e[2],h,sum(c));if(z)out[i?"Belarus_gap":"Belarus_closed"].push(z)}
 return out;
 }
 const keys=["mass","ARI","PF"],directions={mass:1,ARI:1,PF:-1};
 function pairs(rows){let a=[];for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){let x=rows[i],y=rows[j];a.push({a:x.species,b:y.species,ga:x.genus,gb:y.genus,delta:x.y-y.y,signs:Object.fromEntries(keys.map(k=>[k,sign((x[k]-y[k])*directions[k])]))})}return a}
 function desc(rows){let p=pairs(rows),out={n:rows.length,genera:new Set(rows.map(x=>x.genus)).size,pairs:p.length,traits:{}};
 for(let k of keys){let q=p.filter(x=>x.signs[k]);let c=0,w=0,t=0,rc=0,rw=0;for(let r of q){let sy=sign(r.delta);if(!sy)t++;else if(sy===r.signs[k])c++;else w++;if(Math.abs(r.delta)>2*Math.log(2)+1e-10){if(sy===r.signs[k])rc++;else rw++}}
 out.traits[k]={n:q.length,c,w,t,concordance:q.length?(c+t*.5)/q.length:null,K2:{correct:rc,wrong:rw,unresolved:q.length-rc-rw}}}
 let d=p.filter(x=>x.signs.mass*x.signs.PF===-1);out.opposed={n:d.length,PF:d.filter(x=>sign(x.delta)===x.signs.PF).length,mass:d.filter(x=>sign(x.delta)===x.signs.mass).length,tie:d.filter(x=>!sign(x.delta)).length,pairs:d};return out;
 }
 function match(a,b){let names=new Set(b.map(x=>x.species)),x=a.filter(r=>names.has(r.species)),y=b.filter(r=>x.some(s=>s.species===r.species));let by=new Map(y.map(r=>[r.species,r])),p=pairs(x).map(r=>({...r,bdelta:by.get(r.a).y-by.get(r.b).y}));return {n:x.length,roster:x.map(r=>r.species),a:desc(x),b:desc(y),rankAgree:p.filter(r=>sign(r.delta)&&sign(r.delta)===sign(r.bdelta)).length,rankReverse:p.filter(r=>sign(r.delta)*sign(r.bdelta)===-1).length,rankTies:p.filter(r=>!sign(r.delta)||!sign(r.bdelta)).length,pairs:p}}
 function solve(A,b){let n=b.length,M=A.map((r,i)=>[...r,b[i]]);for(let k=0;k<n;k++){let j=k;for(let i=k+1;i<n;i++)if(Math.abs(M[i][k])>Math.abs(M[j][k]))j=i;[M[k],M[j]]=[M[j],M[k]];ok(Math.abs(M[k][k])>1e-12,"singular");let d=M[k][k];M[k]=M[k].map(x=>x/d);for(let i=0;i<n;i++)if(i!==k){let f=M[i][k];M[i]=M[i].map((x,l)=>x-f*M[k][l])}}
 let z=M.map(r=>r[n]);for(let i=0;i<n;i++)near(dot(A[i],z),b[i],"normal eq");return z}
 const models={M:["mass"],MA:["mass","ARI"],MP:["mass","PF"],MAP:["mass","ARI","PF"]};
 function fit(tr,keys,clip){let v=keys.map(k=>tr.map(r=>Math.log(r[k]))),mu=v.map(avg),sd=v.map((r,i)=>Math.sqrt(avg(r.map(x=>(x-mu[i])**2))));ok(sd.every(x=>x>0),"sd");let X=tr.map((r,i)=>[1,...keys.map((k,j)=>(v[j][i]-mu[j])/sd[j])]),y=tr.map(r=>{let p=Math.max(clip,Math.min(1-clip,r.p));return Math.log(p/(1-p))}),n=keys.length+1,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>avg(X.map(x=>x[i]*x[j]))+(i===j&&i>0?.1:0))),b=Array.from({length:n},(_,i)=>avg(X.map((x,j)=>x[i]*y[j]))),beta=solve(A,b);return {keys,mu,sd,beta}}
 function pred(x,y,f){return dot(f.keys.map((k,j)=>(Math.log(x[k])-Math.log(y[k]))/f.sd[j]),f.beta.slice(1))}
 function predict(rows,clip){
 let all=pairs(rows),by=new Map(rows.map(r=>[r.species,r])),mast=[...T.values()].filter(r=>r.p!==null),ng=r=>new Set(r.map(x=>x.genus)).size,fitCache=new Map(),out=[];
 for(let p of all){let gs=[...new Set([p.ga,p.gb])].sort(),tr=mast.filter(r=>!gs.includes(r.genus)),support=tr.length>=6&&ng(tr)>=4;
 if(!support){out.push({...p,trainingN:tr.length,trainingGenera:ng(tr),status:"SUPPORT_STOP"});continue}
 let id=gs.join("|");if(!fitCache.has(id))fitCache.set(id,{training:tr.map(x=>x.species),genera:ng(tr),fits:Object.fromEntries(Object.entries(models).map(([k,v])=>[k,fit(tr,v,clip)]))});
 let v=fitCache.get(id),preds=Object.fromEntries(Object.entries(v.fits).map(([k,f])=>[k,pred(by.get(p.a),by.get(p.b),f)]));out.push({...p,fitKey:id,trainingN:tr.length,trainingGenera:ng(tr),status:"EXECUTED",preds});
 }
 let good=out.filter(p=>p.status==="EXECUTED"),coverage=all.length?good.length/all.length:0,admitted=rows.length>=4&&ng(rows)>=3&&good.length>=6&&coverage>=.6;
 let scope={n:rows.length,genera:ng(rows),pairs:all.length,supported:good.length,coverage,strictAllTargetGenus:{n:mast.filter(r=>!rows.some(x=>x.genus===r.genus)).length,genera:ng(mast.filter(r=>!rows.some(x=>x.genus===r.genus)))},ledger:out};
 // Support stop: no scored predictive model retained if primary gate not met.
 if(!admitted)return {status:"SUPPORT_STOP",...scope,ledger:out.map(({preds,fitKey,...x})=>x)};
 function scores(q,equal=false){if(!q.length)return null;let gg=equal?group(q,x=>[x.ga,x.gb].sort().join("|")):[q];let score=k=>avg(gg.map(g=>avg(g.map(x=>(x.delta-(k==="zero"?0:x.preds[k]))**2))));let mse=Object.fromEntries(["zero",...Object.keys(models)].map(k=>[k,score(k)]));return {n:q.length,groups:gg.length,mse,gain_M:mse.M-mse.MP,gain_MA:mse.MA-mse.MAP,relative_M:1-mse.MP/mse.M,relative_MA:1-mse.MAP/mse.MA}}
 return {status:"EXECUTED",...scope,fitCache:Object.fromEntries(fitCache),scores:scores(good),genusPair:scores(good,true),loo:[...new Set(rows.map(r=>r.genus))].map(g=>({genus:g,score:scores(good.filter(x=>x.ga!==g&&x.gb!==g))}))};
 }
 let settings=[{name:"primary"},{name:"cut5",cut:5},{name:"cut20",cut:20},{name:"h025",h:.25},{name:"h1",h:1},{name:"clip01",clip:.01},{name:"clip02",clip:.02}],arms=[];
 for(let s of settings){let p=panels(s),descriptions=Object.fromEntries(Object.entries(p).map(([k,v])=>[k,desc(v)])),matches={Germany_Austria:match(p.Germany_above,p.Austria),Germany_above_inside:match(p.Germany_above,p.Germany_inside)},forecast=Object.fromEntries(Object.entries(p).map(([k,v])=>[k,predict(v,s.clip??.005)]));let season=[];for(let i=0;i<3;i++){let rows=p.Austria.flatMap(r=>{let x=input.table.find(t=>t.species===r.species),l=x.periods[2*i],u=x.periods[2*i+1];if(l+u<5)return [];return [attach(r.species,l,u,1,1,s.h??.5,l+u)]});season.push({period:i+1,rows,desc:desc(rows)})}
 let allSeason=p.Austria.map(r=>{let t=input.table.find(x=>x.species===r.species),vals=[0,1,2].map(i=>({period:i+1,l:t.periods[2*i],u:t.periods[2*i+1]})).filter(x=>x.l+x.u>=5).map(x=>({...x,sign:sign(Math.log((x.u+(s.h??.5))/(x.l+(s.h??.5))))}));return {species:r.species,periods:vals,reversal:vals.some(x=>x.sign===1)&&vals.some(x=>x.sign===-1)}});
 arms.push({setting:s,panels:p,descriptions,matches,forecast,season,allSeason})}
 return {version:"VP9",census,checks,maxError,arms};
}
if(require.main===module){let fs=require('node:fs');console.log(JSON.stringify(run(JSON.parse(fs.readFileSync(process.argv[2],'utf8')))))}module.exports=run;
