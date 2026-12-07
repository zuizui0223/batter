const fs = require('fs');
function audit(csv1,csv2,summary){
 const parse=s=>{let [h,...l]=s.trim().split(/\r?\n/).map(x=>x.split(","));return l.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))};
 const avg=a=>a.reduce((s,x)=>s+x,0)/a.length, dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),keys=["ARreported","PFreported","plant"], can=summary.env.canopy;
 const obs=new Map(parse(csv2).map(r=>[r.species+"|"+r.forest,r]));
 const bySp=new Map(),byForest=new Map();let qerr=0,terr=0;
 const rows=parse(csv1).filter(x=>x.environment==="canopy").map(x=>{let o=obs.get(x.species+"|"+x.forest);if(!o||!o.canopy)throw Error("missing canopy "+x.species+" "+x.forest);let h=(+o.canopy-can.mean)/can.sd;if(Math.abs(h)<1e-10)throw Error("zero canopy");qerr=Math.max(qerr,Math.abs(+o.q-+x.q));let t=keys.map(k=>+x[k+"_canopy"]/h);if(bySp.has(x.species))terr=Math.max(terr,...t.map((v,i)=>Math.abs(v-bySp.get(x.species)[i])));bySp.set(x.species,t);if(byForest.has(x.forest)&&Math.abs(h-byForest.get(x.forest))>1e-10)throw Error("forest height mismatch");byForest.set(x.forest,h);return{species:x.species,forest:x.forest,y:Math.log(+x.q/(1-+x.q)),t,h}});
 if(rows.length!==119||bySp.size!==25||byForest.size!==13||qerr>1e-8||terr>1e-8)throw Error("source mismatch "+JSON.stringify({n:rows.length,qerr,terr,ns:bySp.size,nf:byForest.size}));
 function solve(A,b){A=A.map((r,i)=>[...r,b[i]]);for(let k=0;k<b.length;k++){let i=k;for(let j=k+1;j<b.length;j++)if(Math.abs(A[j][k])>Math.abs(A[i][k]))i=j;[A[k],A[i]]=[A[i],A[k]];let d=A[k][k];if(Math.abs(d)<1e-9)throw Error("singular");for(let j=k;j<=b.length;j++)A[k][j]/=d;for(let i=0;i<b.length;i++)if(i!==k){let z=A[i][k];for(let j=k;j<=b.length;j++)A[i][j]-=z*A[k][j]}}return A.map(x=>x[b.length]);}
 function design(rows){let fs=[...new Set(rows.map(r=>r.forest))].sort(),h=fs.map(f=>byForest.get(f)),nf=fs.length,groups=[];for(let key of ["species","forest"]){let m=new Map();rows.forEach((r,i)=>{if(!m.has(r[key]))m.set(r[key],[]);m.get(r[key]).push(i)});groups.push(...m.values())}
 function resid(v){let a=v.slice();for(let it=0;it<1000;it++){let max=0;for(let g of groups){let mu=avg(g.map(i=>a[i]));max=Math.max(max,Math.abs(mu));for(let i of g)a[i]-=mu}if(max<1e-12)return a}throw Error("projection not converged")}
 let y=resid(rows.map(r=>r.y)),baseSSE=dot(y,y),v=keys.map((k,j)=>fs.map(f=>resid(rows.map(r=>r.forest===f?r.t[j]:0))));
 let vy=v.map(w=>w.map(a=>dot(a,y))),g=v.map(w=>v.map(z=>w.map(a=>z.map(b=>dot(a,b)))));
 function fit(hh){let xy=vy.map(w=>dot(w,hh)),A=g.map(w=>w.map(z=>z.reduce((s,a,i)=>s+hh[i]*dot(a,hh),0))),b=solve(A,xy);return{AR:b[0],PF:b[1],plant:b[2],T:Math.min(b[2],-b[0]),sse_gain:dot(xy,b),sse_base:baseSSE,R2_partial:dot(xy,b)/baseSSE,rows:rows.length,forests:nf,species:new Set(rows.map(r=>r.species)).size}}
 return{fit,h,fs};
 }
 let d=design(rows),primary=d.fit(d.h),expected=summary.fits.find(x=>x.environment==="canopy"&&x.model==="ARreported+PFreported+plant").beta;
 let replay=Math.max(...[["AR","ARreported_canopy"],["PF","PFreported_canopy"],["plant","plant_canopy"]].map(([a,b])=>Math.abs(primary[a]-expected[b])));if(replay>1e-8)throw Error("replay mismatch "+replay);
 let rng=20261207;function next(){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return(rng>>>0)/4294967296}
 const ge={AR:0,plant:0,T:0,sse_gain:0},perms=[];
 for(let i=0;i<4999;i++){let h=d.h.slice(),ix=d.fs.map((_,i)=>i);for(let j=h.length-1;j>0;j--){let k=Math.floor(next()*(j+1));[h[j],h[k]]=[h[k],h[j]];[ix[j],ix[k]]=[ix[k],ix[j]]}let f=d.fit(h);if(f.AR<=primary.AR+1e-12)ge.AR++;for(let k of ["plant","T","sse_gain"])if(f[k]>=primary[k]-1e-12)ge[k]++;perms.push([i+1,ix.join(":"),f.AR,f.PF,f.plant,f.T,f.sse_gain]);}
 let ranks=Object.fromEntries(Object.entries(ge).map(([k,n])=>[k,(n+1)/5000]));
 let omissions=d.fs.map(f=>{let dd=design(rows.filter(r=>r.forest!==f));return{omitted:f,...dd.fit(dd.h)}});
 let both=omissions.filter(f=>f.AR<0&&f.plant>0).length;
 const dirs=summary.dirsummary.filter(x=>x.method==="capture"&&x.block==="reported_diet_common"&&["ARreported","plant"].includes(x.axis));
 return {result:{primary,permutation:{draws:4999,seed:20261207,ge,ranks,forest_order:d.fs,canopy_m:d.h.map(h=>h*can.sd+can.mean)},omissions,omission_both_signs:both,source_checks:{q_max_abs_diff:qerr,trait_invariance_max_abs_diff:terr,original_beta_max_abs_diff:replay},common_roster_descriptive:dirs.map(x=>({axis:x.axis,forests:x.forests,canopy:x.canopy,canopy_between:x.canopy_between,canopy_within:x.canopy_within})),passes:primary.AR<0&&primary.plant>0&&ranks.AR<=.05&&ranks.plant<=.05&&ranks.T<=.05&&both===13},permutation_csv:"draw,forest_permutation,AR,PF,plant,T,sse_gain\n"+perms.map(x=>x.join(",")).join("\n")+"\n"};
}
const [a,b,c,out]=process.argv.slice(2); if(!a||!b||!c||!out) throw Error('Usage: node audit.cjs matched_interaction_rows.csv observed_species_forest.csv summary.json new_output_directory');
const r=audit(fs.readFileSync(a,'utf8'),fs.readFileSync(b,'utf8'),JSON.parse(fs.readFileSync(c,'utf8'))); fs.mkdirSync(out,{recursive:false});fs.writeFileSync(out+'/RESULT.json',JSON.stringify(r.result,null,2)+'\n');fs.writeFileSync(out+'/permutation_scores.csv',r.permutation_csv);
