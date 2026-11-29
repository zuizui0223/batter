// Offline replay from the pinned V32 JSON; Node.js, no network or dependencies.
const fs=require("node:fs");
function analyze(j){
const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
function rank(a){const v=a.map((x,i)=>({x,i})).sort((a,b)=>a.x-b.x),out=[];for(let i=0;i<v.length;){let k=i+1;while(k<v.length&&v[k].x===v[i].x)k++;for(let t=i;t<k;t++)out[v[t].i]=(i+k-1)/2;i=k}return out}
function rho(a,b){let x=rank(a),y=rank(b),m=mean(x),n=mean(y);let den=Math.sqrt(x.reduce((s,t)=>s+(t-m)**2,0)*y.reduce((s,t)=>s+(t-n)**2,0));return den?x.reduce((s,t,i)=>s+(t-m)*(y[i]-n),0)/den:null}
function* perm(a){if(a.length<=1){yield a;return}for(let i=0;i<a.length;i++)for(let v of perm(a.filter((_,k)=>i!==k)))yield [a[i],...v]}
function corr(a,b){const obs=rho(a,b);if(obs===null)return{rho:null};let all=[...perm(b)].map(v=>rho(a,v)).filter(v=>v!==null),loo=a.map((_,i)=>rho(a.filter((_,k)=>k!==i),b.filter((_,k)=>k!==i))).filter(v=>v!==null);return{rho:obs,negative_direction_p:all.filter(v=>v<=obs+1e-12).length/all.length,two_sided_p:all.filter(v=>Math.abs(v)>=Math.abs(obs)-1e-12).length/all.length,permutations:all.length,loo_range:loo.length?[Math.min(...loo),Math.max(...loo)]:null}}
function gain(a,b){return 100*(1-b/a)}
const novelty={},structure={};let maxErr=0;
for(const [cohort,c] of Object.entries(j.cohorts)){
novelty[cohort]={};
for(const grain of ["5","10"]){const t=c.tests.climate[grain],ds=c.domain_order,rows=[];
for(const [region,r] of Object.entries(t.regions)){
const f=r.folds,tot=f.reduce((s,v)=>s+v.test_blocks,0),weighted=k=>f.reduce((s,v)=>s+v.test_blocks*v[k],0)/tot,novel=weighted("target_pool_mass_in_source_absent_genera"),coverage=weighted("test_incidence_mass_in_cal_pool");
const g={};for(const [i,d] of ds.entries()){for(const a of ["T","A","C"]){const q=f.reduce((s,v)=>s+v.test_blocks*v["G_"+a][i],0)/tot;maxErr=Math.max(maxErr,Math.abs(q-(r.MSE[a][i]-r.MSE.G[i])))}g[d]={GT:gain(r.MSE.T[i],r.MSE.G[i]),GA:gain(r.MSE.A[i],r.MSE.G[i]),AT:gain(r.MSE.T[i],r.MSE.A[i])}}
rows.push({region,novel,coverage,test_blocks:tot,gains:g});}
let corrs={};for(const d of ds){corrs[d]={};for(const x of ["GT","GA"])corrs[d][x]=corr(rows.map(r=>r.novel),rows.map(r=>r.gains[d][x]));}
novelty[cohort][grain]={rows,corrs};
}}
let w=j.cohorts.woody;for(const grain of ["5","10"]){let c=w.tests.climate[grain],s=w.tests.climate_structure[grain],keys=Object.keys(c.regions);if(keys.join()!=Object.keys(s.regions).join())throw Error("woody regions mismatch");let d={};for(const [i,domain] of w.domain_order.entries()){d[domain]={};for(const model of ["C","A","G"]){let rows=keys.map(k=>({region:k,before:c.regions[k].MSE[model][i],after:s.regions[k].MSE[model][i]})),agg=v=>gain(mean(v.map(x=>x.before)),mean(v.map(x=>x.after))),loo=rows.map((_,j)=>agg(rows.filter((_,k)=>k!==j)));d[domain][model]={gain:agg(rows),positive_regions:rows.filter(x=>x.before>x.after).length,loo_range:[Math.min(...loo),Math.max(...loo)],regions:rows.map(x=>({...x,gain:gain(x.before,x.after)}))}}d[domain].AT_climate=gain(c.MSE.T[i],c.MSE.A[i]);d[domain].AT_structure=gain(s.MSE.T[i],s.MSE.A[i]);d[domain].GA_climate=gain(c.MSE.A[i],c.MSE.G[i]);d[domain].GA_structure=gain(s.MSE.A[i],s.MSE.G[i]);}
structure[grain]=d}
return{status:"COMPLETE_RETROSPECTIVE_DIAGNOSTIC",max_fold_reconstruction_error:maxErr,novelty,structure};
}
const result=analyze(JSON.parse(fs.readFileSync(process.argv[2]||"MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json","utf8")));
fs.writeFileSync(process.argv[3]||"V32_SOURCE_NOVELTY_DIAGNOSTIC_RESULT.json",JSON.stringify(result,null,2)+"\n");
