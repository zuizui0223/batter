// node resource_access_mre_diagnostic.cjs RESOURCE_ACCESS_INPUT.json
function mreDiagnostic(input){
 const cols=input.sheet.rows[0],rows=input.sheet.rows.slice(1).map(a=>Object.fromEntries(cols.map((k,i)=>[k,a[i]]))),sum=a=>a.reduce((s,v)=>s+v,0),avg=a=>sum(a)/a.length,sd=a=>Math.sqrt(avg(a.map(v=>(v-avg(a))**2))),dot=(a,b)=>sum(a.map((v,i)=>v*b[i]));
 let checks=0,maxLinearResidual=0,maxLogisticGradient=0,logisticFits=0,linearFits=0;function assert(x,m){checks++;if(!x)throw Error(m)}
 assert(rows.length===65&&new Set(rows.map(x=>x.plotID)).size===65,"row identity");
 for(let r of rows){assert(cols.slice(1).every(k=>Number.isFinite(r[k])),"numeric");for(let [a,b] of [["dead","ndead"],["roost","TreMs_bat_A"],["moth","mothcount_total"],["beetle","carabidae"]]){assert(r[b]>=0,"nonnegative");r[a]=Math.log1p(r[b])}assert(r.MRE>=0,"MRE");r.z=+(r.MRE>0);r.y=Math.log1p(r.MRE)}
 assert(sum(rows.map(r=>r.z))===21,"positive count");
 const E=["DOY","DOY_carabidae","temp_min","elevation","ForMI","SR_trees","cf_share","ndsm_sd","DBHMean","dead","roost"],O="Opn_mean",U="understory_cover",M="moth",G="beetle";
 const settings=[{name:"primary",lambda:4},{name:"ridge1",lambda:1},{name:"ridge16",lambda:16},{name:"noUnderstory",lambda:4,noU:true}];
 function features(st){let a=[...E,O,O+"^2",...(st.noU?[]:[U,"SR_understory",U+"^2"]),M,G,M+"^2",G+"^2"];return {N:[],A:a,I:[...a,M+"*"+O]}}
 const folds={LOPO:rows.map(r=>({id:r.plotID,train:rows.filter(x=>x!==r),test:[r]}))};
 for(let k of ["DOY","elevation"]){let a=rows.map(r=>r[k]).sort((a,b)=>a-b),c=[a[Math.floor(a.length/3)-1],a[Math.floor(2*a.length/3)-1]],groups=Object.values(Object.groupBy(rows,r=>r[k]<=c[0]?0:r[k]<=c[1]?1:2));folds[k]=groups.map((test,i)=>({id:k+"_"+i,train:rows.filter(r=>!test.includes(r)),test}))}
 function solve(A,b){let m=A.map((r,i)=>[...r,b[i]]),n=b.length;for(let i=0;i<n;i++){let j=i;for(let k=i+1;k<n;k++)if(Math.abs(m[k][i])>Math.abs(m[j][i]))j=k;[m[i],m[j]]=[m[j],m[i]];let z=m[i][i];assert(Math.abs(z)>1e-12,"singular");m[i]=m[i].map(v=>v/z);for(let k=0;k<n;k++)if(k!==i){let v=m[k][i];m[k]=m[k].map((w,l)=>w-v*m[i][l])}}return m.map(r=>r[n])}
 function design(tr,te,fs){let base=[...new Set(fs.flatMap(f=>f.includes("*")?f.split("*"):f.endsWith("^2")?[f.slice(0,-2)]:[f]))],loc=Object.fromEntries(base.map(f=>[f,[avg(tr.map(r=>r[f])),sd(tr.map(r=>r[f]))]])),z=(r,f)=>loc[f][1]>1e-12?(r[f]-loc[f][0])/loc[f][1]:0,raw=(r,f)=>f.includes("*")?f.split("*").reduce((v,k)=>v*z(r,k),1):f.endsWith("^2")?z(r,f.slice(0,-2))**2:z(r,f),p=Object.fromEntries(fs.map(f=>[f,[avg(tr.map(r=>raw(r,f))),sd(tr.map(r=>raw(r,f)))]])),enc=r=>[1,...fs.map(f=>p[f][1]>1e-12?(raw(r,f)-p[f][0])/p[f][1]:0)];return {X:tr.map(enc),T:te.map(enc)}}
 function sigmoid(x){return x>=0?1/(1+Math.exp(-x)):Math.exp(x)/(1+Math.exp(x))}
 function softplus(x){return Math.max(0,x)+Math.log1p(Math.exp(-Math.abs(x)))}
 function fit(tr,te,fs,lambda,binary){
  let {X,T}=design(tr,te,fs),n=fs.length+1,Y=tr.map(r=>binary?r.z:r.y),c;
  if(!binary){let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>sum(X.map(r=>r[i]*r[j]))+(i===j&&i>0?lambda:0))),b=Array.from({length:n},(_,i)=>sum(X.map((r,j)=>r[i]*Y[j])));c=solve(A,b);let err=Math.max(...A.map((r,i)=>Math.abs(dot(r,c)-b[i])));maxLinearResidual=Math.max(maxLinearResidual,err);assert(err<1e-7,"linear residual");linearFits++}
  else{
   c=Array(n).fill(0);c[0]=Math.log(avg(Y)/(1-avg(Y)));let loss=c=>sum(X.map((r,j)=>softplus(dot(r,c))-Y[j]*dot(r,c)))+.5*lambda*sum(c.slice(1).map(v=>v*v));let err;
   for(let it=0;it<100;it++){
    let pr=X.map(r=>sigmoid(dot(r,c))),g=Array.from({length:n},(_,i)=>sum(X.map((r,j)=>r[i]*(pr[j]-Y[j])))+(i>0?lambda*c[i]:0));err=Math.max(...g.map(Math.abs));if(err<1e-8)break;
    let H=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>sum(X.map((r,k)=>r[i]*r[j]*pr[k]*(1-pr[k])))+(i===j&&i>0?lambda:0))),step=solve(H,g),old=loss(c),a=1,cn;
    for(let t=0;t<50;t++){cn=c.map((v,i)=>v-a*step[i]);if(loss(cn)<=old+1e-12)break;a/=2}c=cn;
   }
   let pr=X.map(r=>sigmoid(dot(r,c))),g=Array.from({length:n},(_,i)=>sum(X.map((r,j)=>r[i]*(pr[j]-Y[j])))+(i>0?lambda*c[i]:0));err=Math.max(...g.map(Math.abs));maxLogisticGradient=Math.max(maxLogisticGradient,err);assert(err<1e-6,"logistic convergence "+err);logisticFits++;
  }
  return {coef:Object.fromEntries(fs.map((k,i)=>[k,c[i+1]])),pred:T.map(r=>binary?sigmoid(dot(r,c)):dot(r,c))};
 }
 function metrics(ledger,type,mods,base){
  let loss=(r,m)=>type==="binaryCE"?-(r.z*Math.log(Math.max(1e-15,r[m]))+(1-r.z)*Math.log(Math.max(1e-15,1-r[m]))):type==="binaryBrier"?(r.z-r[m])**2:(r.y-r[m])**2;
  let z=type==="positive"?ledger.filter(r=>r.z):ledger;let out={};for(let m of mods){let d=z.map(r=>loss(r,base)-loss(r,m)),b=avg(z.map(r=>loss(r,base))),s=avg(z.map(r=>loss(r,m))),loo=d.map((_,i)=>avg(d.filter((_,j)=>j!==i)));out[m]={loss:s,relGain:100*(b-s)/b,positive:d.filter(x=>x>1e-12).length,n:z.length,looMin:Math.min(...loo),byFold:Object.values(Object.groupBy(z,r=>r.fold)).map(g=>({fold:g[0].fold,n:g.length,gain:avg(g.map(r=>loss(r,base)-loss(r,m)))}))};assert(Math.abs(avg(d)-(b-s))<1e-10,"gain check")}return out;
 }
 let results=[];
 for(let st of settings)for(let [name,fs] of Object.entries(folds)){
  let support=fs.map(f=>({fold:f.id,train:f.train.length,trainPos:sum(f.train.map(r=>r.z)),trainNeg:f.train.length-sum(f.train.map(r=>r.z)),test:f.test.length,testPos:sum(f.test.map(r=>r.z))}));let binOK=support.every(x=>x.train>=30&&x.trainPos>=8&&x.trainNeg>=8),posOK=support.every(x=>x.trainPos>=12&&(name==="LOPO"||x.testPos>=1));
  if(!binOK){results.push({setting:st.name,fold:name,status:"BINARY_SUPPORT_STOP",support});continue}
  let fset=features(st),ledger=[],coefs=[];
  for(let f of fs){let l=f.test.map(r=>({id:r.plotID,fold:f.id,z:r.z,y:r.y}));for(let [m,k] of Object.entries(fset)){let b=fit(f.train,f.test,k,st.lambda,true);coefs.push({fold:f.id,model:m,type:"binary",coef:b.coef});b.pred.forEach((v,i)=>l[i]["b"+m]=v);if(posOK){let p=fit(f.train.filter(r=>r.z),f.test,k,st.lambda,false);coefs.push({fold:f.id,model:m,type:"positive",coef:p.coef});p.pred.forEach((v,i)=>l[i]["p"+m]=v)}}if(posOK)for(let r of l){for(let [b,p] of [["N","N"],["A","A"],["I","A"],["A","I"],["I","I"]])r[b+p]=r["b"+b]*r["p"+p]}ledger.push(...l)}
  assert(ledger.length===65&&new Set(ledger.map(r=>r.id)).size===65,"fold coverage");
  let signs=Object.fromEntries(["binary","positive"].filter(k=>k==="binary"||posOK).map(k=>{let a=coefs.filter(r=>r.type===k&&r.model==="I");return [k,{negative:a.filter(r=>r.coef["moth*Opn_mean"]<0).length,n:a.length}]}));
  results.push({setting:st.name,fold:name,status:posOK?"EXECUTED":"POSITIVE_SUPPORT_STOP",support,signs,binaryCE:metrics(ledger,"binaryCE",["bN","bA","bI"],"bA"),binaryBrier:metrics(ledger,"binaryBrier",["bN","bA","bI"],"bA"),...(posOK?{positive:metrics(ledger,"positive",["pN","pA","pI"],"pA"),combined:metrics(ledger,"combined",["NN","AA","IA","AI","II"],"AA")} : {}),ledger,coefs});
 }
 return {audit:{checks,linearFits,logisticFits,maxLinearResidual,maxLogisticGradient,plots:65,positivePlots:21},results}
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(mreDiagnostic(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2));}
module.exports=mreDiagnostic;
