// Usage: node italy_openness_conditional.cjs italy_structure_prey.csv italy_passes.csv
const fs=require("fs"),crypto=require("crypto");function blob(b){return crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")}
function run(envText,obsText){
 const assert=(q,s)=>{if(!q)throw Error(s)},sum=x=>x.reduce((a,b)=>a+b,0),mean=x=>sum(x)/x.length,dot=(a,b)=>sum(a.map((v,i)=>v*b[i]));
 const parse=s=>{let l=s.trim().split(/\r?\n/).map(x=>x.split(",")),h=l.shift();return l.map(x=>{assert(x.length===h.length,"CSV width");return Object.fromEntries(h.map((k,i)=>[k,x[i]]))})};
 let env=parse(envText),obs=parse(obsText),ps=[...new Set(env.map(x=>x.plot))].sort(),sp=[...new Set(obs.filter(x=>x.exact_species==="True").map(x=>x.taxon))].sort();
 assert(env.length===40&&obs.length===680&&ps.length===20&&sp.length===10,"source census");
 const unique=(a,key)=>{let m=new Map;for(let r of a){let k=key(r);assert(!m.has(k),"duplicate");m.set(k,r)}return m};
 let em=unique(env,r=>r.plot+"|"+r.layer),om=unique(obs,r=>r.plot+"|"+r.layer+"|"+r.taxon);
 let rows=ps.map(p=>{let l=em.get(p+"|ground"),u=em.get(p+"|canopy"),keys=["Mean_tree_height_m","Mean_basal_area_m2_ha","Mean_DBH_cm"];assert(l&&u&&keys.every(k=>l[k]===u[k]),"stand mismatch");let st=keys.map(k=>l[k]).join("|"),x=(+u.open_sky_pct- +l.open_sky_pct)/10;assert(Number.isFinite(x),"openness");let counts=sp.map(s=>["ground","canopy"].map(k=>{let r=om.get(p+"|"+k+"|"+s);assert(r&&r.exact_species==="True"&&r.passes!==""&&Number.isInteger(+r.passes)&&+r.passes>=0,"count");return +r.passes}));return {p,st,x,counts}});
 let lf=[0];function lc(n,k){if(k<0||k>n)throw Error("comb");while(lf.length<=n){let j=lf.length;lf.push(lf[j-1]+Math.log(j))}return lf[n]-lf[k]-lf[n-k]}
 function pairData(cut){let p=[];for(let r of rows)for(let i=0;i<sp.length;i++)for(let j=i+1;j<sp.length;j++){let [li,hi]=r.counts[i],[lj,hj]=r.counts[j],ni=li+hi,nj=lj+hj,h=hi+hj,N=ni+nj;if(Math.min(ni,nj)<cut||h===0||h===N)continue;let l=Math.max(0,h-nj),u=Math.min(h,ni),z=[];for(let a=l;a<=u;a++)z.push(lc(ni,a)+lc(nj,h-a));assert(hi>=l&&hi<=u&&z.length>=2,"support");p.push({p:r.p,st:r.st,x:r.x,i,j,key:i+"|"+j,N,l,u,hi,z})}return p}
 let maxNorm=0,maxSwap=0,maxGradient=0;
 function stats(r,t){let v=r.z.map((z,k)=>z+(k+r.l)*t),m=Math.max(...v),e=v.map(z=>Math.exp(z-m)),s=sum(e),p=e.map(z=>z/s),a=sum(p.map((z,k)=>z*(k+r.l))),variance=sum(p.map((z,k)=>z*(k+r.l-a)**2)),loss=(m+Math.log(s)-v[r.hi-r.l])/r.N;maxNorm=Math.max(maxNorm,Math.abs(sum(p)-1));return [loss,(a-r.hi)/r.N,variance/r.N]}
 function weights(a,group){let g=new Map;for(let r of a){let k=group(r);if(!g.has(k))g.set(k,new Map);let m=g.get(k);m.set(r.p,(m.get(r.p)||0)+1)}return a.map(r=>1/(g.size*g.get(group(r)).size*g.get(group(r)).get(r.p)))}
 function linear(A,b){A=A.map((v,i)=>[...v,b[i]]);let n=b.length;for(let i=0;i<n;i++){let j=i;for(let k=i+1;k<n;k++)if(Math.abs(A[k][i])>Math.abs(A[j][i]))j=k;[A[i],A[j]]=[A[j],A[i]];let d=A[i][i];assert(Math.abs(d)>1e-14,"singular");for(let k=i;k<=n;k++)A[i][k]/=d;for(let k=0;k<n;k++){if(k===i)continue;let w=A[k][i];for(let j=i;j<=n;j++)A[k][j]-=w*A[i][j]}}return A.map(r=>r[n])}
 function fit(train,mode,ridge,group){
   const n=sp.length,d=mode===1?n:2*n,w=weights(train,group);
   function design(r){let a=Array(d).fill(0);a[r.i]=1;a[r.j]=-1;if(mode===2){a[n+r.i]=r.x;a[n+r.j]=-r.x}return a}
   let X=train.map(design),z=Array(d).fill(0);
   function obj(z,deriv=false){let v=.5*ridge*dot(z,z),g=z.map(x=>ridge*x),H=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?ridge:0));for(let k=0;k<train.length;k++){let a=X[k],[f,b,c]=stats(train[k],dot(a,z));v+=w[k]*f;if(deriv)for(let i=0;i<d;i++){g[i]+=w[k]*b*a[i];for(let j=0;j<d;j++)H[i][j]+=w[k]*c*a[i]*a[j]}}return {v,g,H}}
   let conv=false,iter=0;for(;iter<60;iter++){let {v,g,H}=obj(z,true),err=Math.max(...g.map(Math.abs));if(err<1e-10){conv=true;break}let s=linear(H,g),t=1;let zz;while(t>=2**-24){zz=z.map((v,i)=>v-t*s[i]);if(obj(zz).v<=v+1e-14)break;t/=2}assert(t>=2**-24,"line search");z=zz}let grad=Math.max(...obj(z,true).g.map(Math.abs));assert(conv||grad<1e-8,"optimizer");maxGradient=Math.max(maxGradient,grad);return {z,grad,predict:r=>dot(design(r),z)}
 }
 function calc(cut,split,ridge,single=false){
   const all=pairData(cut),pmap=new Map;for(let r of all){if(!pmap.has(r.key))pmap.set(r.key,new Set);pmap.get(r.key).add(r.st)}const recurrent=new Set([...pmap].filter(([k,v])=>v.size>=3).map(([k])=>k));let use=all.filter(r=>recurrent.has(r.key));if(single)use=use.filter(r=>r.key===sp.indexOf("Barbastella barbastellus")+"|"+sp.indexOf("Pipistrellus pipistrellus"));
   let groups=new Set(use.map(r=>r.st)),taxa=new Set(use.flatMap(r=>[r.i,r.j])),pairs=new Set(use.map(r=>r.key)),base={cut,split,ridge,single,all_informative_pairs:all.length,recurring_pairs:pairs.size,species:taxa.size,stand_groups:groups.size,eligible_rows:use.length};
   if(!single&&(pairs.size<3||taxa.size<3||groups.size<5))return {...base,status:"SUPPORT_STOP"};
   if(single&&groups.size<3)return {...base,status:"SUPPORT_STOP"};
   const grp=r=>split==="stand"?r.st:r.p,folds=[],preds=[];
   for(let k of [...new Set(use.map(grp))].sort()){
     let donor=use.filter(r=>grp(r)!==k),g=new Map;for(let r of donor){if(!g.has(r.key))g.set(r.key,new Set);g.get(r.key).add(r.st)}let ok=new Set([...g].filter(([p,s])=>s.size>=2).map(([p])=>p));let tr=donor.filter(r=>ok.has(r.key)),te=use.filter(r=>grp(r)===k&&ok.has(r.key));if(!tr.length||!te.length)continue;assert(!tr.some(r=>grp(r)===k),"leak");let I=fit(tr,1,ridge,grp),O=fit(tr,2,ridge,grp),w=weights(te,grp);let losses=[0,0,0];for(let i=0;i<te.length;i++){let r=te[i],v=[0,I.predict(r),O.predict(r)].map(t=>stats(r,t)[0]);for(let j=0;j<3;j++)losses[j]+=w[i]*v[j];preds.push({plot:r.p,stand:r.st,pair:[sp[r.i],sp[r.j]],observed_upper:r.hi,log_odds_I:I.predict(r),log_odds_O:O.predict(r),loss:v})}folds.push({group:k,train:tr.length,test:te.length,losses,gain:losses[1]-losses[2]})}
   if(!folds.length)return {...base,status:"NO_HELD_SUPPORT"};
   let m=[0,1,2].map(i=>mean(folds.map(r=>r.losses[i]))),g=folds.map(r=>r.gain);return {...base,status:single?"SINGLE_PAIR_EXPLORATORY":"EXPLORATORY_SCORED",fold_count:folds.length,scored_rows:preds.length,losses:m,gain:m[1]-m[2],positive_folds:g.filter(v=>v>0).length,leave_one_fold_gain_range:g.length>1?[Math.min(...g.map(v=>(sum(g)-v)/(g.length-1))),Math.max(...g.map(v=>(sum(g)-v)/(g.length-1)))]:null,folds,preds}
 }
 const sets=[calc(5,"stand",.02),calc(1,"stand",.02),calc(2,"stand",.02),calc(5,"stand",.02,true),calc(1,"plot",.02),calc(1,"stand",.005),calc(1,"stand",.08)];
 // Independent swap of the conditional table and finite-difference score gradient.
 let graderr=0,checks=0;for(let r of pairData(1))for(let t of [-2,0,2]){let rr={...r,l:r.l,u:r.u,hi:r.l+r.u-r.hi,z:[...r.z].reverse()};maxSwap=Math.max(maxSwap,Math.abs(stats(r,t)[0]-stats(rr,-t)[0]));let h=1e-5;graderr=Math.max(graderr,Math.abs((stats(r,t+h)[0]-stats(r,t-h)[0])/(2*h)-stats(r,t)[1]));checks++}assert(maxNorm<1e-12&&maxSwap<1e-10&&graderr<1e-8,"audit");
 return {status:"COMPLETE_SUPPORT_AUDIT_AND_EXPLORATORY_SCORES",source:{plots:ps.length,stand_proxy_groups:new Set(rows.map(x=>x.st)).size,species:sp,all_passes:sum(obs.map(x=>+x.passes)),exact_passes:sum(obs.filter(x=>x.exact_species==="True").map(x=>+x.passes))},sets,audit:{checks,maxNorm,maxSwap,graderr,maxGradient},limits:["trap-level sky openness proxy, not detector vegetation","archived same forest; no independent external validation","primary support gate fixed before scoring","conditional margins remove common plot effect only, not species-dependent detection"]};
}
const a=fs.readFileSync(process.argv[2]),b=fs.readFileSync(process.argv[3]);
if(blob(a)!=="d6e819e43669fecc5228f585cda8e4e05a9ccd83"||blob(b)!=="b188ea3a83c2b7b1e31a81047e2db252c237176e")throw Error("source pin");
fs.writeFileSync("italy_openness_conditional_result.json",JSON.stringify(run(a.toString(),b.toString()),null,2)+"\n");
