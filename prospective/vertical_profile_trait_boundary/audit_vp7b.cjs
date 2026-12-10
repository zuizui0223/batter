// node audit_vp7b.cjs VP7B_RESULT.json
function audit(r){
 let checks=0,max=0;const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length,dot=(a,b)=>sum(a.map((x,i)=>x*b[i])),near=(x,y,m)=>{let e=Math.abs(x-y);checks++;max=Math.max(max,e);if(!Number.isFinite(e)||e>1e-9)throw Error(m+" "+e)};
 const chol=(A,b)=>{let n=b.length,L=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let x=A[i][j];for(let k=0;k<j;k++)x-=L[i][k]*L[j][k];L[i][j]=i===j?Math.sqrt(x):x/L[j][j]}let z=[];for(let i=0;i<n;i++)z[i]=(b[i]-dot(L[i].slice(0,i),z.slice(0,i)))/L[i][i];let y=Array(n).fill(0);for(let i=n-1;i>=0;i--){let q=z[i];for(let j=i+1;j<n;j++)q-=L[j][i]*y[j];y[i]=q/L[i][i]}return y};
 for(let a of r.arms)for(let [target,res] of Object.entries(a.res)){
 if(res.status!=="EXECUTED")continue;let tr=a.panels[res.train],te=a.panels[target],n=tr.length;
 for(let [name,m] of Object.entries(res.models)){
 let keys=m.fit.keys,k=keys.length,cols=keys.map(z=>tr.map(x=>x["r_"+z])),xc=cols.map(x=>{let mu=mean(x);return x.map(y=>y-mu)}),yc=tr.map(x=>x.y-mean(tr.map(z=>z.y)));
 let A=xc.map((x,i)=>xc.map((y,j)=>2*dot(x,y)/(n-1)+(i===j?.1:0))),B=xc.map(x=>2*dot(x,yc)/(n-1)),beta=chol(A,B);
 for(let i=0;i<k;i++){near(beta[i],m.fit.beta[i],"beta");near(B[i],m.fit.b[i],"rhs");for(let j=0;j<k;j++)near(A[i][j],m.fit.A[i][j],"A")}
 for(let p of m.rows){let a=te[p.i],b=te[p.j];near(a.y-b.y,p.y,"contrast");near(dot(keys.map(z=>a["r_"+z]-b["r_"+z]),beta),p.pred,"held pred")}
 near(mean(m.rows.map(p=>(p.y-p.pred)**2)),m.metrics.mse,"mse");
 if(m.fit.bounds){let j=keys.indexOf("PF"),l=chol(A,keys.map((_,i)=>+(i===j))),weights=tr.map((_,i)=>2*sum(l.map((x,k)=>x*xc[k][i]))/(n-1));near(sum(weights.map(Math.abs)),m.fit.bounds.L,"L");for(let i=0;i<n;i++)near(weights[i],m.fit.bounds.weights[i].w,"linear weight");for(let b of m.fit.bounds.intervals){near(b.lo,beta[j]-Math.log(b.K)*sum(weights.map(Math.abs)),"lo");near(b.hi,beta[j]+Math.log(b.K)*sum(weights.map(Math.abs)),"hi")}}
 }
 for(let [key,c] of Object.entries(res.contrasts)){let [x,y]=key.split("_to_"),A=res.models[x],B=res.models[y],s=(a,b)=>mean(a.map(x=>(x.y-x.pred)**2))-mean(b.map(x=>(x.y-x.pred)**2));near(c.gain,s(A.rows,B.rows),"gain");for(let z of c.loo){let f=p=>p.ga!==z.genus&&p.gb!==z.genus;near(z.gain,s(A.rows.filter(f),B.rows.filter(f)),"loo gain")}}
 }
 let prim=r.arms[0];return {checks,maxerror:max,scope:"Independent covariance-identity and Cholesky ridge replay, exact coefficient weight and saved score check; not new field evidence",rankIdentity:Object.fromEntries(Object.entries(prim.panels).map(([k,p])=>[k,{identical:p.every(x=>x.r_mass===x.r_PF),pairs:p.map(x=>({species:x.species,massRank:x.r_mass,lowFrequencyRank:x.r_PF}))}]))}
}
if(require.main===module)console.log(JSON.stringify(audit(JSON.parse(require('node:fs').readFileSync(process.argv[2],'utf8'))),null,2));module.exports=audit;
