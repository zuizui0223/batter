function run(j,csv){
 const ls=csv.trim().split(/\r?\n/),h=ls.shift().split(","),map=new Map();for(const l of ls){const a=l.split(",");if(a.length!==h.length)throw Error("csv width");const x=Object.fromEntries(h.map((k,i)=>[k,a[i]])),key=[x.forest,x.condition,x.species].join("|");if(map.has(key))throw Error("duplicate");map.set(key,x);}
 const ts=new Map(j.traits.map((t,i)=>[t.species,{...t,i}])),rows=[],excluded=[];
 for(const r of j.rows){const key=[r.forest,r.condition,r.species].join("|"),x=map.get(key),t=ts.get(r.species);
 if(!x||!["analysis_mass_g","det_fruit","det_nect","det_inv"].every(k=>x[k]!==""&&Number.isFinite(+x[k]))||!(+x.analysis_mass_g>0)){excluded.push(key);continue;}
 if(+x.low!==r.low||+x.high!==r.high||Math.abs(+x.effort_ratio-r.effort_ratio)>1e-8)throw Error("join");
 if(r.low+r.high<5){excluded.push(key);continue;}
 const a=Math.log(t.LD3/t.FL),b=Math.log(t.LD5/t.FL),X=[Math.log(t.AR),(a+b)/2,a-b,Math.log(t.PF),+x.det_fruit/100,+x.det_nect/100,+x.det_inv/100,Math.log(+x.analysis_mass_g),a,b];
 if(X.some(v=>!Number.isFinite(v))||!(r.effort_ratio>0))throw Error("nonfinite");
 rows.push({...r,i:t.i,genus:r.species.split("_")[0],y:Math.log((r.high+.5)/(r.low+.5)/r.effort_ratio),X});}
 const uniq=(a,k)=>[...new Map(a.map(r=>[r[k],r])).values()], count=a=>({rows:a.length,species:uniq(a,"species").length,genera:uniq(a,"genus").length,forests:uniq(a,"forest").length});
 const K=(a,b)=>j.K_triangle[Math.max(a.i,b.i)][Math.min(a.i,b.i)];
 function weights(a){const fm=new Map();for(const r of a){if(!fm.has(r.forest))fm.set(r.forest,new Map());const cm=fm.get(r.forest);cm.set(r.condition,(cm.get(r.condition)||0)+1);}return a.map(r=>1/fm.size/fm.get(r.forest).size/fm.get(r.forest).get(r.condition));}
 function solve(A,y){const n=y.length,L=Array.from({length:n},()=>new Float64Array(n));
 for(let i=0;i<n;i++)for(let k=0;k<=i;k++){let v=A[i][k];for(let q=0;q<k;q++)v-=L[i][q]*L[k][q];if(i===k){if(!(v>0))throw Error("not SPD");L[i][k]=Math.sqrt(v);}else L[i][k]=v/L[k][k];}
 function rhs(b){const z=new Float64Array(n),u=new Float64Array(n);for(let i=0;i<n;i++){let v=b[i];for(let k=0;k<i;k++)v-=L[i][k]*z[k];z[i]=v/L[i][i];}for(let i=n-1;i>=0;i--){let v=z[i];for(let k=i+1;k<n;k++)v-=L[k][i]*u[k];u[i]=v/L[i][i];}return u;}
 const ay=rhs(y),ao=rhs(Array(n).fill(1)),b=ay.reduce((a,b)=>a+b,0)/ao.reduce((a,b)=>a+b,0),alpha=ay.map((v,i)=>v-b*ao[i]);let err=0;
 for(let i=0;i<n;i++){let v=b;for(let k=0;k<n;k++)v+=A[i][k]*alpha[k];err=Math.max(err,Math.abs(v-y[i]));}return{alpha,b,err};}
 const pop=s=>[0,1,2].filter(k=>s&(1<<k)).length;
 const settings=["P_fixed","T_fixed","P_subset","T_subset","P_rotate","T_rotate"];
 function summarise(preds,setting){
 const metrics=a=>{const w=weights(a),mse=Array(8).fill(0),mae=Array(8).fill(0);a.forEach((r,i)=>r.pred[setting].forEach((p,k)=>{mse[k]+=w[i]*(r.y-p)**2;mae[k]+=w[i]*Math.abs(r.y-p);}));return{mse,mae};};
 const v=metrics(preds),byForest=uniq(preds,"forest").map(r=>({forest:r.forest,...metrics(preds.filter(x=>x.forest===r.forest))}));
 const perc=(a,b)=>(a-b)/a;const shap=e=>{const p=[0,0,0],fac=[1,1,2,6];for(let i=0;i<3;i++)for(let s=0;s<8;s++)if(!(s&(1<<i)))p[i]+=fac[pop(s)]*fac[2-pop(s)]/6*(e[s]-e[s|(1<<i)])/e[0];return p;};
 const diff=(s,t)=>({mse:perc(v.mse[s],v.mse[t]),mae:perc(v.mae[s],v.mae[t]),positive_forests:byForest.filter(f=>f.mse[t]<f.mse[s]).length,delete_each_forest:byForest.map((f,i)=>{const q=byForest.filter((_,k)=>k!==i);return{forest:f.forest,gain:perc(q.reduce((a,x)=>a+x.mse[s],0),q.reduce((a,x)=>a+x.mse[t],0))};})});
 const contrasts={S_beyond_AR:diff(1,5),L_beyond_AR:diff(1,3),S_vs_L:diff(3,5),L_conditional:diff(5,7),S_conditional:diff(3,7),axes_beyond_AR:diff(1,7),S_only:diff(0,4),L_only:diff(0,2),AR_only:diff(0,1),AR_beyond_S:diff(4,5),AR_beyond_axes:diff(6,7)};
 const d=contrasts.S_beyond_AR,q=contrasts.S_vs_L;
 return{...v,byForest,shapley_mse:shap(v.mse),shapley_mae:shap(v.mae),contrasts,shape_gate:d.mse>0&&d.mae>0&&d.positive_forests>byForest.length/2&&d.delete_each_forest.every(x=>x.gain>0)&&q.mse>0&&q.mae>0};}
 function evaluate(a,strict){const preds=[],coeff=[],skipped=[];let solves=0,maxResidual=0,rotMax=0;
 for(const {forest} of uniq(a,"forest")){const tf=a.filter(r=>r.forest===forest);for(const genus of strict?uniq(tf,"genus").map(r=>r.genus):[null]){
 const train=a.filter(r=>r.forest!==forest&&(!strict||r.genus!==genus)),test=tf.filter(r=>!strict||r.genus===genus),c=count(train);
 if(c.forests<5||c.species<8||c.genera<5){skipped.push({forest,genus,train:c});continue;}
 const u=uniq(train,"species"),stats=u[0].X.map((_,k)=>{const mean=u.reduce((s,r)=>s+r.X[k],0)/u.length,sd=Math.sqrt(u.reduce((s,r)=>s+(r.X[k]-mean)**2,0)/u.length);return[mean,sd>1e-12?sd:1];});
 const feat=r=>r.X.map((v,k)=>(v-stats[k][0])/stats[k][1]),X=train.map(feat),T=test.map(feat),n=train.length,w=weights(train).map(v=>v*n);
 const rotate=x=>[x[0],(x[8]+x[9])/Math.SQRT2,(x[8]-x[9])/Math.SQRT2,...x.slice(3,8)];
 const R=X.map(rotate),RT=T.map(rotate),bg=(a,b)=>a[3]*b[3]+(a[4]*b[4]+a[5]*b[5]+a[6]*b[6])/3+a[7]*b[7];
 for(let i=0;i<n;i++)for(let k=0;k<n;k++)rotMax=Math.max(rotMax,Math.abs(R[i][1]*R[k][1]+R[i][2]*R[k][2]-(X[i][8]*X[k][8]+X[i][9]*X[k][9])));
 const base=Array.from({length:n},(_,i)=>Float64Array.from({length:n},(_,k)=>K(train[i],train[k])+(i===k?1/w[i]:0)));
 const tbase=test.map(r=>Float64Array.from({length:n},(_,k)=>K(r,train[k])));
 const bm=X.map(x=>Float64Array.from(X,y=>bg(x,y))),tbm=T.map(x=>Float64Array.from(X,y=>bg(x,y)));
 const corr=u.reduce((s,r)=>s+feat(r)[1]*feat(r)[2],0)/u.length;
 const led=test.map(r=>({forest:r.forest,condition:r.condition,species:r.species,genus:r.genus,y:r.y,low:r.low,high:r.high,pred:Object.fromEntries(settings.map(s=>[s,[]]))}));
 for(const setting of settings){const fullBg=setting[0]==="T",subset=setting.endsWith("subset"),rot=setting.endsWith("rotate"),Z=rot?R:X,U=rot?RT:T;
 for(let mask=0;mask<8;mask++){const div=subset?Math.max(1,pop(mask)):3,wing=(x,y)=>{let v=0;for(let g=0;g<3;g++)if(mask&(1<<g))v+=x[g]*y[g];return v/div;};
 const A=base.map((r,i)=>Float64Array.from(r,(v,k)=>v+(fullBg?bm[i][k]:0)+wing(Z[i],Z[k])));
 const {alpha,b,err}=solve(A,train.map(r=>r.y));solves++;maxResidual=Math.max(maxResidual,err);
 for(let i=0;i<test.length;i++){let val=b;for(let k=0;k<n;k++)val+=(tbase[i][k]+(fullBg?tbm[i][k]:0)+wing(U[i],Z[k]))*alpha[k];led[i].pred[setting].push(val);}
 if(mask===7&&!subset)coeff.push({forest,genus,setting,beta:[0,1,2].map(g=>Z.reduce((a,x,k)=>a+x[g]*alpha[k],0)/3),physical_LS_train_corr:corr,physical_sd:stats.slice(0,3).map(x=>x[1])});
 }}
 preds.push(...led);}}
 return{support:count(a),scored:count(preds),solves,maxResidual,rotMax,skipped,summary:Object.fromEntries(settings.map(s=>[s,summarise(preds,s)])),coeff,preds};}
 return{groups:["AR","L","S"],mask_order:["none","AR","L","AR+L","S","AR+S","L+S","AR+L+S"],excluded,results:{forest5:evaluate(rows,false),strict5:evaluate(rows,true),forest10:evaluate(rows.filter(r=>r.low+r.high>=10),false),strict10:evaluate(rows.filter(r=>r.low+r.high>=10),true)}};
}
if(require.main===module){const fs=require("fs");const [j,c,out]=process.argv.slice(2);fs.writeFileSync(out,JSON.stringify(run(JSON.parse(fs.readFileSync(j,"utf8")),fs.readFileSync(c,"utf8")),null,2));}
module.exports=run;
