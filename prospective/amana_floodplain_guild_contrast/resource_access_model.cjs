// node resource_access_model.cjs RESOURCE_ACCESS_INPUT.json
function accessModel(input) {
 const cols=input.sheet.rows[0],rows=input.sheet.rows.slice(1).map(a=>Object.fromEntries(cols.map((k,i)=>[k,a[i]])));
 const sum=a=>a.reduce((s,v)=>s+v,0),avg=a=>sum(a)/a.length,sd=a=>Math.sqrt(avg(a.map(v=>(v-avg(a))**2))),dot=(a,b)=>sum(a.map((v,i)=>v*b[i]));
 let checks=0,maxResidual=0;
 function assert(x,m){checks++;if(!x)throw Error(m)}
 assert(rows.length===65&&new Set(rows.map(r=>r.plotID)).size===65,"plot census");
 for(let r of rows){assert(typeof r.plotID==="string"&&cols.slice(1).every(k=>typeof r[k]==="number"&&Number.isFinite(r[k])),"complete numeric");assert(["ndead","TreMs_bat_A","mothcount_total","carabidae","SRE","MRE","LRE","Ppip"].every(k=>r[k]>=0),"nonnegative");assert(r.Opn_mean>=0&&r.Opn_mean<=100&&r.understory_cover>=0&&r.understory_cover<=100,"cover");for(let [a,b] of [["dead","ndead"],["roost","TreMs_bat_A"],["moth","mothcount_total"],["beetle","carabidae"]])r[a]=Math.log1p(r[b])}
 const E=["DOY","DOY_carabidae","temp_min","elevation","ForMI","SR_trees","cf_share","ndsm_sd","DBHMean","dead","roost"],O="Opn_mean",U="understory_cover",M="moth",G="beetle",outcomes=["SRE","LRE","MRE","Ppip","SRE_minus_LRE"];
 const outcome=(r,k)=>k==="SRE_minus_LRE"?Math.log1p(r.SRE)-Math.log1p(r.LRE):Math.log1p(r[k]);
 const settings=[{name:"primary",lambda:4,squares:true},{name:"ridge1",lambda:1,squares:true},{name:"ridge16",lambda:16,squares:true},{name:"linear",lambda:4,squares:false},{name:"noUnderstory",lambda:4,squares:true,noU:true}];
 function specs(st,supply=false){
  const sq=k=>st.squares?[k+"^2"]:[];
  if(supply){let e=E.filter(k=>k!=="DOY_carabidae");return {N:[],E:e,O:[...e,O,...sq(O)],U:[...e,O,...sq(O),U,"SR_understory",...sq(U)]}}
  let s=[...E,O,...sq(O),...(st.noU?[]:[U,"SR_understory",...sq(U)])],a=[...s,M,G,...sq(M),...sq(G)];
  return {N:[],E,S:s,A:a,I:[...a,M+"*"+O],...(st.noU?{}:{C:[...a,M+"*"+U],G:[...a,G+"*"+U],J:[...a,M+"*"+O,M+"*"+U,G+"*"+U]})}
 }
 function solve(A,b){let m=A.map((r,i)=>[...r,b[i]]),n=b.length;for(let i=0;i<n;i++){let j=i;for(let k=i+1;k<n;k++)if(Math.abs(m[k][i])>Math.abs(m[j][i]))j=k;[m[i],m[j]]=[m[j],m[i]];let z=m[i][i];assert(Math.abs(z)>1e-12,"singular");m[i]=m[i].map(v=>v/z);for(let k=0;k<n;k++)if(k!==i){let v=m[k][i];m[k]=m[k].map((w,l)=>w-v*m[i][l])}}return m.map(r=>r[n])}
 function fit(tr,te,features,k,lambda){
  let base=[...new Set(features.flatMap(f=>f.includes("*")?f.split("*"):f.endsWith("^2")?[f.slice(0,-2)]:[f]))],loc=Object.fromEntries(base.map(f=>[f,[avg(tr.map(r=>r[f])),sd(tr.map(r=>r[f]))]]));
  let z=(r,f)=>loc[f][1]>1e-12?(r[f]-loc[f][0])/loc[f][1]:0;
  let fval=(r,f)=>f.includes("*")?f.split("*").reduce((v,q)=>v*z(r,q),1):f.endsWith("^2")?z(r,f.slice(0,-2))**2:z(r,f);
  let p=Object.fromEntries(features.map(f=>[f,[avg(tr.map(r=>fval(r,f))),sd(tr.map(r=>fval(r,f)))]]));
  let design=r=>[1,...features.map(f=>p[f][1]>1e-12?(fval(r,f)-p[f][0])/p[f][1]:0)];
  let X=tr.map(design),Y=tr.map(r=>outcome(r,k)),n=features.length+1;
  let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>sum(X.map(r=>r[i]*r[j]))+(i===j&&i>0?lambda:0))),b=Array.from({length:n},(_,i)=>sum(X.map((r,j)=>r[i]*Y[j]))),c=solve(A,b),err=Math.max(...A.map((r,i)=>Math.abs(dot(r,c)-b[i])));maxResidual=Math.max(maxResidual,err);assert(err<1e-7,"normal eq");
  return {pred:te.map(r=>dot(design(r),c)),coef:Object.fromEntries(features.map((f,i)=>[f,c[i+1]])),intercept:c[0],scale:{base:loc,derived:p},predict:r=>dot(design(r),c)};
 }
 const folds={LOPO:rows.map(r=>({id:r.plotID,train:rows.filter(x=>x!==r),test:[r]}))};
 for(let key of ["DOY","elevation"]){let a=rows.map(r=>r[key]).sort((a,b)=>a-b),c=[a[Math.floor(a.length/3)-1],a[Math.floor(2*a.length/3)-1]],groups=Object.values(Object.groupBy(rows,r=>r[key]<=c[0]?0:r[key]<=c[1]?1:2));folds[key]=groups.map((test,i)=>({id:key+"_"+i,train:rows.filter(r=>!test.includes(r)),test}));}
 const comparisons=[["S","E"],["A","S"],["I","A"],["C","A"],["G","A"],["J","A"],["I","N"],["A","N"]],spCmp=[["O","E"],["U","O"],["U","N"]];
 function score(ledger,modelNames,pairs){
  let metrics=Object.fromEntries(modelNames.map(m=>[m,{mse:avg(ledger.map(r=>(r[m]-r.obs)**2)),mae:avg(ledger.map(r=>Math.abs(r[m]-r.obs))),bias:avg(ledger.map(r=>r[m]-r.obs))}]));
  let gains={};for(let [a,b] of pairs){if(!modelNames.includes(a)||!modelNames.includes(b))continue;let ds=ledger.map(r=>(r[b]-r.obs)**2-(r[a]-r.obs)**2),g=avg(ds),loo=ds.map((_,i)=>avg(ds.filter((_,j)=>j!==i))),by=Object.values(Object.groupBy(ledger,r=>r.fold));gains[a+"-"+b]={gain:g,rel:100*g/metrics[b].mse,positive:ds.filter(x=>x>1e-12).length,n:ds.length,looMin:Math.min(...loo),looMax:Math.max(...loo),byFold:by.map(z=>({fold:z[0].fold,n:z.length,gain:avg(z.map(r=>(r[b]-r.obs)**2-(r[a]-r.obs)**2))}))};assert(Math.abs(g-(metrics[b].mse-metrics[a].mse))<1e-10,"gain identity")}
  return {metrics,gains}
 }
 let results=[];
 for(let st of settings)for(let k of [...outcomes,...(st.noU?[]:["mothcount_total"])])for(let [foldName,fs] of Object.entries(folds)){
   if(fs.some(f=>f.train.length<30||foldName!=="LOPO"&&f.test.length<8)){results.push({setting:st.name,outcome:k,fold:foldName,status:"SUPPORT_STOP",support:fs.map(f=>[f.train.length,f.test.length])});continue}
   let supply=k==="mothcount_total",ms=specs(st,supply),models=Object.keys(ms),ledger=[],coefs=[];
   for(let f of fs){let l=f.test.map(r=>({id:r.plotID,fold:f.id,obs:outcome(r,k)}));for(let [m,features] of Object.entries(ms)){let res=fit(f.train,f.test,features,k,st.lambda);coefs.push({fold:f.id,model:m,coef:res.coef});res.pred.forEach((v,i)=>l[i][m]=v)}ledger.push(...l)}
   assert(ledger.length===65&&new Set(ledger.map(r=>r.id)).size===65,"fold coverage");
   let full={},signs={};for(let [m,features] of Object.entries(ms)){let f=fit(rows,[],features,k,st.lambda);full[m]=f.coef;signs[m]=Object.fromEntries(features.filter(f=>f.includes("*")||supply&&f===U).map(f=>[f,{positive:coefs.filter(x=>x.model===m&&x.coef[f]>0).length,n:fs.length}]))}
   results.push({setting:st.name,outcome:k,fold:foldName,status:"EXECUTED",...score(ledger,models,supply?spCmp:comparisons),full,signs,ledger,coefs})
 }
 let mid=(k)=>rows.map(r=>r[k]).sort((a,b)=>a-b)[Math.floor(rows.length/2)],support={};for(let x of [O,U]){let a={};for(let r of rows){let k=(r[M]>mid(M)?"high":"low")+"M_"+(r[x]>mid(x)?"high":"low")+"X";a[k]=(a[k]||0)+1}support[x]={thresholds:[mid(M),mid(x)],counts:a}}
 let stats=Object.fromEntries(["Opn_mean","understory_cover","mothcount_total","carabidae","SRE","MRE","LRE","Ppip","elevation","DOY"].map(k=>[k,{min:Math.min(...rows.map(r=>r[k])),max:Math.max(...rows.map(r=>r[k])),mean:avg(rows.map(r=>r[k])),zero:rows.filter(r=>r[k]===0).length}]));
 return {audit:{checks,maxResidual,plots:rows.length,foldSupport:Object.fromEntries(Object.entries(folds).map(([k,fs])=>[k,fs.map(f=>f.test.length)])),stats,support},results};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(accessModel(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2));}
module.exports=accessModel;
