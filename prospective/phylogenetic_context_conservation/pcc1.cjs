function prepare(raw,names,method,min=5,cap=30){
 const ni=new Map(names.map((n,i)=>[n,i])),[h,...rs]=raw.trim().split(/\r?\n/).map(x=>x.split(","));
 let d=rs.map(r=>{if(r.length!==h.length)throw Error("CSV");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))});
 if(d.length!==594||new Set(d.map(r=>r.species)).size!==194)throw Error("inventory");
 d=d.filter(r=>r.method===method&&+r.records>=min&&r.tree_match==="True"&&ni.has(r.species)&&r.forest!=="PedrasGrandes"&&r.low!==""&&r.high!==""&&+r.effort_ratio>0);
 d=Object.values(Object.groupBy(d,r=>r.forest+"|"+r.condition)).filter(a=>a.length>=2).flat();
 return d.map(r=>{if(+r.low+ +r.high!==+r.records)throw Error("counts");let n=Math.min(cap,+r.records),h=n*+r.high/+r.records+.5,l=n*+r.low/+r.records+.5;return {...r,tip:ni.get(r.species),guild:"intercept",y:Math.log(h/l/+r.effort_ratio),v:1/h+1/l}});
}

function trees(z){
 const names=Array.from({length:z["names.npy"].shape[0]},(_,i)=>z["names.npy"].get(i)),a=z["ages_ma.npy"],n=names.length;
 if(a.shape.join(",")!==`20,${n},${n}`||new Set(names).size!==n)throw Error("tree shape");
 let ks=[],roots=[];
 for(let t=0;t<20;t++){
 let root=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++){let v=a.get(t*n*n+i*n+j);if(Math.abs(v-a.get(t*n*n+j*n+i))>1e-8||v<0||(i===j&&Math.abs(v)>1e-8))throw Error("tree symmetry");root=Math.max(root,v)}
 roots.push(root);ks.push(Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>1-a.get(t*n*n+i*n+j)/root)));
 }
 let K=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>ks.reduce((s,k)=>s+k[i][j]/20,0)));
 return {names,K,ks,roots}
}

function score(rows,K,fit,B=9999,seed=81704){
 const n=rows.length,g=fit.detail,L=g.l;
 const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 function lower(v){let x=Float64Array.from(v);for(let i=0;i<n;i++){let s=x[i];for(let j=0;j<i;j++)s-=L[i*n+j]*x[j];x[i]=s/L[i*n+i]}return x}
 let u=lower(new Float64Array(n).fill(1)),un=Math.sqrt(dot(u,u));u=u.map(x=>x/un);
 let y=lower(Float64Array.from(rows,r=>r.y)),uy=dot(u,y);y=y.map((x,i)=>x-uy*u[i]);
 function whiten(k){let tmp=new Float64Array(n*n),w=new Float64Array(n*n),b=new Float64Array(n);
 for(let j=0;j<n;j++){for(let i=0;i<n;i++){let a=rows[i],c=rows[j],s=+(a.tip===c.tip),f=+(a.forest===c.forest),t=K[a.tip][c.tip];b[i]=[t,s,f,s*f,t*f][k]}let x=lower(b);for(let i=0;i<n;i++)tmp[i*n+j]=x[i]}
 for(let i=0;i<n;i++){let x=lower(tmp.subarray(i*n,(i+1)*n));w.set(x,i*n)}
 let wu=Float64Array.from({length:n},(_,i)=>dot(w.subarray(i*n,(i+1)*n),u)),uw=dot(u,wu);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)w[i*n+j]=w[i*n+j]-u[i]*wu[j]-wu[i]*u[j]+uw*u[i]*u[j];
 return w}
 let W=[0,1,2,3,4].map(whiten),G=W.map(a=>W.map(b=>dot(a,b))),A=G.slice(0,4).map((r,i)=>[...r.slice(0,4),r[4]]),pivots=[];
 for(let i=0;i<4;i++){let p=i;for(let j=i+1;j<4;j++)if(Math.abs(A[j][i])>Math.abs(A[p][i]))p=j;[A[i],A[p]]=[A[p],A[i]];let v=A[i][i];if(Math.abs(v)<1e-10*Math.max(...G.map((r,j)=>r[j])))throw Error("rank deficient");pivots.push(v);for(let j=i;j<5;j++)A[i][j]/=v;for(let k=0;k<4;k++)if(k!==i){let q=A[k][i];for(let j=i;j<5;j++)A[k][j]-=q*A[i][j]}}
 let coef=A.map(r=>r[4]),D=Float64Array.from(W[4],(v,i)=>v-coef.reduce((s,c,j)=>s+c*W[j][i],0)),tr=0,ss=dot(D,D);
 for(let i=0;i<n;i++)tr+=D[i*n+i];let info=ss/2,rawInfo=G[4][4]/2;
 function quad(x){let q=0;for(let i=0;i<n;i++){let s=D[i*n+i]*x[i];for(let j=0;j<i;j++)s+=2*D[i*n+j]*x[j];q+=x[i]*s}return q}
 let obs=.5*(quad(y)-tr),sd=Math.sqrt(info),rng=seed>>>0;
 function uniform(){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return ((rng>>>0)+.5)/4294967296}
 let draws=0,exceed=0,sum=0,sq=0;
 if(B>0){let x=new Float64Array(n);for(let b=0;b<B;b++){for(let i=0;i<n;i+=2){let r=Math.sqrt(-2*Math.log(uniform())),a=2*Math.PI*uniform();x[i]=r*Math.cos(a);if(i+1<n)x[i+1]=r*Math.sin(a)}let z=.5*(quad(x)-tr);if(z>=obs)exceed++;sum+=z;sq+=z*z;draws++}}
 return {u:obs,z:obs/sd,information:info,raw_information:rawInfo,information_fraction:info/rawInfo,nuisance_coefficients:coef,gram:G,pivot_ratio:Math.min(...pivots.map(Math.abs))/Math.max(...pivots.map(Math.abs)),orthogonality:W.slice(0,4).map(w=>dot(w,D)),draws,exceed,p:draws?(exceed+1)/(draws+1):null,simulation_mean:draws?sum/draws:null,simulation_sd:draws?Math.sqrt(sq/draws-(sum/draws)**2):null,trace:tr}
}

function run(rows,K,models,B=9999){
 let fits={};for(let [id,active] of Object.entries({M0:[0,1,2,3],M1:[0,1,2,3,4]})){let f=models(rows,K,active);let gap=Math.abs(f.runs[0].val-f.runs[1].val);if(gap>1e-5||f.kkt>1e-4)throw Error("convergence "+id+" "+f.kkt+" "+gap);fits[id]=f}
 let m0=fits.M0,m1=fits.M1,t=m1.t;
 let res={rows:rows.length,taxa:new Set(rows.map(r=>r.species)).size,forests:new Set(rows.map(r=>r.forest)).size,models:Object.fromEntries(Object.entries(fits).map(([id,f])=>[id,{active:f.active,t:f.t,val:f.val,kkt:f.kkt,runs:f.runs,beta:f.detail.beta}])),gain:m0.val-m1.val,context_total_share:t[4]/t.reduce((s,x)=>s+x,0),context_forest_share:t[4]/(t[2]+t[3]+t[4]),score:score(rows,K,m0,B)};
 return res
}
module.exports={prepare,trees,score,run};
