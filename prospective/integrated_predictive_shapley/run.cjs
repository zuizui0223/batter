function run(j,csv){
 const lines=csv.trim().split(/\r?\n/),head=lines.shift().split(",");
 const map=new Map();for(const l of lines){const a=l.split(",");if(a.length!==head.length)throw Error("CSV width");const x=Object.fromEntries(head.map((h,i)=>[h,a[i]]));const k=[x.forest,x.condition,x.species].join("|");if(map.has(k))throw Error("duplicate key");map.set(k,x);}
 const ts=new Map(j.traits.map((t,i)=>[t.species,{...t,i}])),fs=new Map(j.sites.map(t=>[t.forest,t]));
 const groups=["wing","acoustic","diet","mass","forest","interaction"];
 const excluded=[],rows=[];
 for(const r of j.rows){const k=[r.forest,r.condition,r.species].join("|"),x=map.get(k),t=ts.get(r.species),f=fs.get(r.forest);
 if(!x||!["analysis_mass_g","det_fruit","det_nect","det_inv"].every(k=>x[k]!==""&&Number.isFinite(+x[k]))||!(+x.analysis_mass_g>0)){excluded.push({key:k,reason:"missing diet/mass or source row"});continue;}
 if(+x.low!==r.low||+x.high!==r.high||Math.abs(+x.effort_ratio-r.effort_ratio)>1e-8)throw Error("count/effort mismatch "+k);
 if(r.low+r.high<5){excluded.push({key:k,reason:"count<5"});continue;}
 const X=[[Math.log(t.AR),Math.log(t.LD3/t.FL),Math.log(t.LD5/t.FL)],[Math.log(t.PF)],[+x.det_fruit/100,+x.det_nect/100,+x.det_inv/100],[Math.log(+x.analysis_mass_g)],[f.canopy,f.profile]];
 if(X.flat().some(v=>!Number.isFinite(v))||!(r.effort_ratio>0))throw Error("nonfinite "+k);
 rows.push({...r,i:t.i,genus:r.species.split("_")[0],y:Math.log((r.high+.5)/(r.low+.5)/r.effort_ratio),X});
 }
 const K=(a,b)=>j.K_triangle[Math.max(a.i,b.i)][Math.min(a.i,b.i)];
 const uniq=(a,k)=>Array.from(new Map(a.map(r=>[r[k],r])).values());
 const count=a=>({rows:a.length,species:uniq(a,"species").length,genera:uniq(a,"genus").length,forests:uniq(a,"forest").length});
 function weights(a){const fm=new Map();for(const r of a){if(!fm.has(r.forest))fm.set(r.forest,new Map());const cm=fm.get(r.forest);cm.set(r.condition,(cm.get(r.condition)||0)+1);}return a.map(r=>1/fm.size/fm.get(r.forest).size/fm.get(r.forest).get(r.condition));}
 function solve(A,y){const n=y.length,L=Array.from({length:n},()=>new Float64Array(n));for(let i=0;i<n;i++)for(let k=0;k<=i;k++){let v=A[i][k];for(let h=0;h<k;h++)v-=L[i][h]*L[k][h];if(i===k){if(!(v>0))throw Error("non SPD");L[i][k]=Math.sqrt(v);}else L[i][k]=v/L[k][k];}
 function rhs(b){const z=new Float64Array(n),u=new Float64Array(n);for(let i=0;i<n;i++){let v=b[i];for(let k=0;k<i;k++)v-=L[i][k]*z[k];z[i]=v/L[i][i];}for(let i=n-1;i>=0;i--){let v=z[i];for(let k=i+1;k<n;k++)v-=L[k][i]*u[k];u[i]=v/L[i][i];}return u;}
 const ay=rhs(y),ao=rhs(Array(n).fill(1)),b=ay.reduce((a,b)=>a+b,0)/ao.reduce((a,b)=>a+b,0),alpha=ay.map((v,i)=>v-b*ao[i]);let err=0;for(let i=0;i<n;i++){let v=b;for(let k=0;k<n;k++)v+=A[i][k]*alpha[k];err=Math.max(err,Math.abs(v-y[i]));}return{alpha,b,err};}
 const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0)/a.length;
 const fac=[1,1,2,6,24,120,720];
 function shap(values){const base=values[0],v=values.map(e=>(base-e)/base),phi=Array(6).fill(0);for(let i=0;i<6;i++)for(let s=0;s<64;s++)if(!(s&(1<<i))){let k=0;for(let h=0;h<6;h++)if(s&(1<<h))k++;phi[i]+=fac[k]*fac[5-k]/fac[6]*(v[s|(1<<i)]-v[s]);}return{baseline:base,full:values[63],gain:v[63],shapley:Object.fromEntries(groups.map((g,i)=>[g,phi[i]])),closure:phi.reduce((a,b)=>a+b,0)-v[63]};}
 function evaluate(a,strict){const foldKeys=uniq(a, "forest").map(r=>r.forest),preds=[],skipped=[];let solves=0,maxResidual=0;
 for(const forest of foldKeys){const h=a.filter(r=>r.forest===forest);const gs=strict?uniq(h,"genus").map(r=>r.genus):[null];for(const genus of gs){const test=h.filter(r=>!strict||r.genus===genus),train=a.filter(r=>r.forest!==forest&&(!strict||r.genus!==genus));const c=count(train);if(c.forests<5||c.species<8||c.genera<5){skipped.push({forest,genus,train:c,test:test.length});continue;}
 const stats=groups.slice(0,5).map((_,g)=>{const u=uniq(train,g===4?"forest":"species");return train[0].X[g].map((_,k)=>{const m=u.reduce((s,r)=>s+r.X[g][k],0)/u.length,sd=Math.sqrt(u.reduce((s,r)=>s+(r.X[g][k]-m)**2,0)/u.length);return[m,sd>1e-12?sd:1];});});
 const feats=r=>{const x=r.X.map((g,i)=>g.map((v,k)=>(v-stats[i][k][0])/stats[i][k][1]));x.push(x.slice(0,4).flat().flatMap(t=>x[4].map(e=>t*e)));return x;};
 const X=train.map(feats),T=test.map(feats),n=train.length,w=weights(train).map(v=>v*n);
 const mats=Array.from({length:7},(_,g)=>Array.from({length:n},(_,i)=>Float64Array.from({length:n},(_,k)=>g===0?K(train[i],train[k])+(i===k?1/w[i]:0):dot(X[i][g-1],X[k][g-1]))));
 const tm=Array.from({length:7},(_,g)=>test.map((r,i)=>Float64Array.from({length:n},(_,k)=>g===0?K(r,train[k]):dot(T[i][g-1],X[k][g-1]))));
 const ledger=test.map(r=>({forest:r.forest,condition:r.condition,species:r.species,genus:r.genus,low:r.low,high:r.high,y:r.y,pred:[]}));
 for(let s=0;s<64;s++){const ix=[0,...groups.map((_,g)=>g+1).filter(g=>s&(1<<(g-1)))];const A=mats[0].map((r,i)=>Float64Array.from(r,(v,k)=>ix.slice(1).reduce((z,g)=>z+mats[g][i][k],v)));const {alpha,b,err}=solve(A,train.map(r=>r.y));solves++;maxResidual=Math.max(maxResidual,err);for(let i=0;i<test.length;i++){let val=b;for(const g of ix)for(let k=0;k<n;k++)val+=tm[g][i][k]*alpha[k];ledger[i].pred.push(val);}}
 preds.push(...ledger);
 }}
 if(!preds.length)return{support:count(a),skipped,solves};
 function score(a){const w=weights(a),mse=Array(64).fill(0),mae=Array(64).fill(0);a.forEach((r,i)=>r.pred.forEach((v,k)=>{mse[k]+=w[i]*(r.y-v)**2;mae[k]+=w[i]*Math.abs(r.y-v);}));return{mse,mae,shapley_mse:shap(mse),shapley_mae:shap(mae)};}
 const totals=score(preds),byForest=uniq(preds,"forest").map(r=>({forest:r.forest,n:preds.filter(x=>x.forest===r.forest).length,...score(preds.filter(x=>x.forest===r.forest)).shapley_mse}));return{support:count(a),scored:count(preds),skipped,solves,maxResidual,...totals,byForest,preds};
 }
 return{groups,support:count(rows),excluded,results:{forest5:evaluate(rows,false),strict5:evaluate(rows,true),forest10:evaluate(rows.filter(r=>r.low+r.high>=10),false),strict10:evaluate(rows.filter(r=>r.low+r.high>=10),true)}};
}
if(require.main===module){const fs=require("fs");const [j,c,out]=process.argv.slice(2);fs.writeFileSync(out,JSON.stringify(run(JSON.parse(fs.readFileSync(j,"utf8")),fs.readFileSync(c,"utf8")),null,2));}
module.exports=run;
