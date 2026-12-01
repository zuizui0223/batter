const fs=require('fs'),path=require('path');
function analyse(prev,intake){
const group=(a,key)=>{const m={};for(const r of a)(m[key(r)]??=[]).push(r);return m};
const mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
const median=a=>{const x=[...a].sort((a,b)=>a-b);return (x[(x.length-1)>>1]+x[x.length>>1])/2};
const costa=Object.fromEntries(Object.entries(group(intake.source_rows,x=>x[0])).map(([sp,a])=>[sp,{FME:median(a.map(r=>r[1]))/1000,duration:median(a.map(r=>r[2]))}]));
const names=prev.joined.map(r=>r.species);
if(new Set(names).size!==16||names.length!==16)throw Error("target roster mismatch");
const cohorts={};
for(const preference of ["carajas_first","costa_first"]){
  const rows=prev.joined.filter(r=>Number.isFinite(r.AR)&&r.AR>0).map(r=>{
    const old=Number.isFinite(r.FME)&&Number.isFinite(r.duration)?{FME:r.FME,duration:r.duration}:null;
    const cs=costa[r.species]??null;
    const source=preference==="carajas_first"?(old?"Carajas":cs?"Costa":null):(cs?"Costa":old?"Carajas":null);
    const a=source==="Carajas"?old:cs;
    return {...r,FME:a?.FME??null,duration:a?.duration??null,source,PPV:source==="Costa"?intake.published_QDA_positive_predictive_value[r.species]:null};
  }).filter(r=>r.source&&r.FME>0&&r.duration>0);
  cohorts[preference]=rows;
  cohorts[preference+"_PPV_screen"]=rows.filter(r=>r.source!=="Costa"||r.PPV>=.5);
}
function solve(A,b){
const M=A.map((r,i)=>[...r,b[i]]),p=b.length;
for(let i=0;i<p;i++){let j=i;for(let k=i+1;k<p;k++)if(Math.abs(M[k][i])>Math.abs(M[j][i]))j=k;[M[i],M[j]]=[M[j],M[i]];if(Math.abs(M[i][i])<1e-12)throw Error("singular");const v=M[i][i];for(let k=i;k<=p;k++)M[i][k]/=v;for(let j=0;j<p;j++){if(j===i)continue;const q=M[j][i];for(let k=i;k<=p;k++)M[j][k]-=q*M[i][k]}}return M.map(r=>r[p]);
}
function pred(train,test,cols,target,center){
 const gg=group(train,r=>r.genus),ng=Object.keys(gg).length,w=train.map(r=>1/(ng*gg[r.genus].length)),wm=a=>a.reduce((s,x,i)=>s+w[i]*x,0);
 const specs=cols.map(k=>{
 if(k==="guild"||k==="source")return {k,mu:0,sd:1,within:null};
 let within=null;
 if(center&&["FME","duration"].includes(k)){within={};for(const src of ["Carajas","Costa"]){const ind=train.map((r,i)=>r.source===src?i:-1).filter(i=>i>=0);if(!ind.length)throw Error("source absent");within[src]=ind.reduce((s,i)=>s+w[i]*Math.log(train[i][k]),0)/ind.reduce((s,i)=>s+w[i],0)}}
 const raw=r=>Math.log(r[k])-(within?within[r.source]:0);
 const a=train.map(raw),mu=wm(a),sd=Math.sqrt(wm(a.map(x=>(x-mu)**2)));
 if(!(sd>1e-10)){if(test.some(r=>Math.abs(raw(r)-mu)>1e-10))throw Error("unseen variation");return{k,mu,sd:1,within}}
 return{k,mu,sd,within};
 });
 const X=r=>[1,...specs.map(({k,mu,sd,within})=>k==="guild"?+(r.guild==="open"):k==="source"?+(r.source==="Costa"):(Math.log(r[k])-(within?within[r.source]:0)-mu)/sd)];
 const xx=train.map(X),p=cols.length+1;
 const A=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>wm(xx.map(x=>x[i]*x[j]))+(i===j&&i>0?1:0)));
 const b=Array.from({length:p},(_,i)=>wm(xx.map((x,j)=>x[i]*train[j][target])));
 const beta=solve(A,b);
 return test.map(r=>X(r).reduce((s,x,i)=>s+x*beta[i],0));
}
const out={status:"EXPLORATORY_MATCHED_TRAIT_DIAGNOSTIC",prior_roster:16,cohorts:{}};
for(const [name,rows] of Object.entries(cohorts)){
 const gs=Object.keys(group(rows,r=>r.genus)).sort(),sources=Object.fromEntries(Object.entries(group(rows,r=>r.source)).map(([k,v])=>[k,{n:v.length,genera:[...new Set(v.map(r=>r.genus))].sort()}]));
 const record={n:rows.length,genera:gs.length,sources,roster:rows.map(({species,genus,AR,FME,duration,source,PPV,guild})=>({species,genus,AR,FME,duration,source,PPV,guild})),admitted:rows.length>=8&&gs.length>=5&&gs.every(g=>new Set(rows.filter(r=>r.genus!==g).map(r=>r.source)).size===2),results:{}};
 out.cohorts[name]=record;
 if(!record.admitted)continue;
 for(const mode of ["source_guild","guild_only","no_covariates","source_guild_centered"]){
 const base=mode==="guild_only"?["guild"]:mode==="no_covariates"?[]:["source","guild"];
 const models={B:base,W:[...base,"AR"],A:[...base,"FME","duration"],WA:[...base,"AR","FME","duration"],F:[...base,"FME"],D:[...base,"duration"]};
 const center=mode==="source_guild_centered";record.results[mode]={};
 for(const target of ["delta","forest_logratio","riparian_logratio"]){
 const predictions=[];for(const g of gs){const train=rows.filter(r=>r.genus!==g),test=rows.filter(r=>r.genus===g);
 const p=Object.fromEntries(Object.entries(models).map(([k,cols])=>[k,pred(train,test,cols,target,center)]));
 test.forEach((r,i)=>predictions.push({species:r.species,genus:r.genus,observed:r[target],...Object.fromEntries(Object.keys(models).map(k=>[k,p[k][i]]))}));}
 const per=Object.fromEntries(Object.entries(group(predictions,r=>r.genus)).map(([g,v])=>[g,Object.fromEntries(Object.keys(models).map(k=>[k,mean(v.map(r=>(r[k]-r.observed)**2))]))]));
 const mse=Object.fromEntries(Object.keys(models).map(k=>[k,mean(Object.values(per).map(r=>r[k]))]));
 const comparisons=[["W","B"],["A","B"],["WA","B"],["WA","W"],["WA","A"],["F","B"],["D","B"]];
 const imp=Object.fromEntries(comparisons.map(([a,b])=>[a+"_vs_"+b,{pct:100*(1-mse[a]/mse[b]),genera_better:Object.values(per).filter(r=>r[a]<r[b]).length,total_genera:gs.length}]));
 record.results[mode][target]={mse,imp,per_genus:per,predictions};
 }
 }
}
out.overlap_costa_carajas=prev.joined.filter(r=>Number.isFinite(r.FME)&&costa[r.species]).map(r=>({species:r.species,Carajas:{FME:r.FME,duration:r.duration},Costa:costa[r.species]}));
return out;
}
const read=n=>JSON.parse(fs.readFileSync(path.join(__dirname,n),'utf8'));
console.log(JSON.stringify(analyse(read('trait_transfer_results.json'),read('matched_trait_v2_source.json')),null,2));
