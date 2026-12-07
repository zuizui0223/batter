function prep(raw,names,sites,canopy,min=5,cap=30,axis="profile"){
 const parse=s=>{let [h,...rs]=s.trim().split(/\r?\n/).map(x=>x.split(","));return rs.map(r=>{if(r.length!==h.length)throw Error("csv");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})};
 const ca=new Map(parse(canopy).map(r=>[r.forest,r])),env=new Map(parse(sites).filter(r=>r.containing_complete==="True"&&r[axis]!==""&&(axis!=="neighborhood"||+r.complete_in_3x3>=3)).map(r=>{let c=ca.get(r.forest);if(!c||Math.abs(+r.lat-+c.lat)>1e-6||Math.abs(+r.lon-+c.lon)>1e-6)throw Error("env match");return [r.forest,{profile:+r[axis],canopy:+c.canopy}]}));
 const ni=new Map(names.map((n,i)=>[n,i]));let d=parse(raw).filter(r=>r.method==="capture"&&+r.records>=min&&r.tree_match==="True"&&ni.has(r.species)&&r.forest!=="PedrasGrandes"&&r.low!==""&&r.high!==""&&+r.effort_ratio>0&&env.has(r.forest));
 d=Object.values(Object.groupBy(d,r=>r.forest+"|"+r.condition)).filter(a=>a.length>=2).flat();
 return d.map(r=>{if(+r.low+ +r.high!==+r.records)throw Error("counts");let n=Math.min(cap,+r.records),h=n*+r.high/+r.records+.5,l=n*+r.low/+r.records+.5;return {...r,...env.get(r.forest),tip:ni.get(r.species),y:Math.log(h/l/+r.effort_ratio),v:1/h+1/l}});
}

function fit(train,test,K,active){
 const n=train.length,p=3,avg=a=>a.reduce((s,x)=>s+x,0)/a.length,dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 const uniq=[...new Map(train.map(r=>[r.forest,r])).values()],stats=["profile","canopy"].map(k=>{let v=uniq.map(r=>r[k]),m=avg(v),sd=Math.sqrt(avg(v.map(x=>(x-m)**2)));if(!(sd>1e-12))throw Error("no gradient");return {m,sd,min:Math.min(...v),max:Math.max(...v)}});
 const feat=r=>[1,(r.profile-stats[0].m)/stats[0].sd,(r.canopy-stats[1].m)/stats[1].sd],X=train.map(feat),T=test.map(feat),y=Float64Array.from(train,r=>r.y),v=Float64Array.from(train,r=>r.v);
 function kernels(a,b,za,zb){let s=+(a.tip===b.tip),f=+(a.forest===b.forest),k=K[a.tip][b.tip],zz=za*zb;return [k,s,f,s*f,k*f,s*zz,k*zz]}
 const mats=active.map(k=>Float64Array.from({length:n*n},(_,j)=>{let a=Math.floor(j/n),b=j%n;return kernels(train[a],train[b],X[a][1],X[b][1])[k]}));
 function chol(A,n){let L=new Float64Array(n*n);for(let i=0;i<n;i++){for(let j=0;j<=i;j++){let s=A[i*n+j];for(let k=0;k<j;k++)s-=L[i*n+k]*L[j*n+k];if(i===j){if(!(s>0))throw Error("non PD "+s);L[i*n+j]=Math.sqrt(s)}else L[i*n+j]=s/L[j*n+j]}}return L}
 function solve(L,b,n){let x=Float64Array.from(b);for(let i=0;i<n;i++){let s=x[i];for(let j=0;j<i;j++)s-=L[i*n+j]*x[j];x[i]=s/L[i*n+i]}for(let i=n-1;i>=0;i--){let s=x[i];for(let j=i+1;j<n;j++)s-=L[j*n+i]*x[j];x[i]=s/L[i*n+i]}return x}
 const logdet=(L,n)=>{let s=0;for(let i=0;i<n;i++)s+=2*Math.log(L[i*n+i]);return s};
 const cols=Array.from({length:p},(_,j)=>Float64Array.from(X,x=>x[j]));
 function obj(t,detail=false){
 let c=new Float64Array(n*n);for(let k=0;k<t.length;k++)if(t[k])for(let j=0;j<c.length;j++)c[j]+=t[k]*mats[k][j];for(let i=0;i<n;i++)c[i*n+i]+=v[i];
 let L=chol(c,n),cy=solve(L,y,n),U=cols.map(x=>solve(L,x,n)),A=Float64Array.from({length:p*p},(_,j)=>dot(cols[Math.floor(j/p)],U[j%p])),b=cols.map(x=>dot(x,cy)),LA=chol(A,p),beta=solve(LA,b,p),al=Float64Array.from(cy,(z,i)=>z-U.reduce((s,u,j)=>s+u[i]*beta[j],0)),val=.5*(logdet(L,n)+logdet(LA,p)+dot(y,al)),Ai=cols.map((_,j)=>solve(LA,Float64Array.from({length:p},(_,i)=>+(i===j)),p));
 if(detail)return {val,beta,al,L,U,Ai,t};
 let proj=new Float64Array(n*n),unit=new Float64Array(n);
 for(let j=0;j<n;j++){unit[j]=1;let x=solve(L,unit,n);unit[j]=0;let w=Ai.map(a=>a.reduce((s,z,i)=>s+z*U[i][j],0));for(let i=0;i<n;i++){let s=x[i]-al[i]*al[j];for(let a=0;a<p;a++)s-=U[a][i]*w[a];proj[i*n+j]=s}}
 return {val,grad:mats.map(k=>.5*dot(k,proj))}
 }
 function optimize(start){let x=Array.from(start),s=obj(x),m=x.length,H=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j)*.1)),it=0;for(;it<250;it++){let pg=s.grad.map((g,i)=>x[i]<1e-10?Math.min(g,0):g),err=Math.max(...pg.map(Math.abs));if(err<2e-6)break;let dir=H.map((h,i)=>x[i]<1e-10&&s.grad[i]>0?0:-dot(h,pg));for(let i=0;i<m;i++)if(x[i]<1e-10&&dir[i]<0)dir[i]=0;if(dot(dir,s.grad)>=-1e-15)dir=pg.map(x=>-.05*x);let a=1,q,t,dx;for(let ls=0;ls<40;ls++){t=x.map((v,i)=>Math.max(0,v+a*dir[i]));dx=t.map((v,i)=>v-x[i]);if(Math.max(...dx.map(Math.abs))<1e-13){a*=.5;continue}q=obj(t);if(q.val<=s.val+1e-4*dot(dx,s.grad)+1e-13)break;q=null;a*=.5}if(!q){H=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j)*.02));dir=pg.map(x=>-.001*x);t=x.map((v,i)=>Math.max(0,v+dir[i]));dx=t.map((v,i)=>v-x[i]);q=obj(t);if(q.val>s.val+1e-10)break}let yy=q.grad.map((v,i)=>v-s.grad[i]),sy=dot(dx,yy);if(sy>1e-12){let Hy=H.map(h=>dot(h,yy)),yh=dot(yy,Hy);H=H.map((h,i)=>h.map((v,j)=>v+(sy+yh)*dx[i]*dx[j]/(sy*sy)-(Hy[i]*dx[j]+dx[i]*Hy[j])/sy))}else H=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j)*.05));x=t;s=q}
 return {t:x,val:s.val,grad:s.grad,kkt:Math.max(...s.grad.map((g,i)=>Math.abs(x[i]<1e-8?Math.min(g,0):g))),it}}
 let runs=[optimize(active.map(k=>k===0?1:.3)),optimize(active.map(k=>k===0?.2:.7))],best=runs.reduce((a,b)=>a.val<b.val?a:b),gap=Math.abs(runs[0].val-runs[1].val);
 if(gap>1e-5||runs.some(r=>r.kkt>1e-4))throw Error("convergence "+JSON.stringify(runs));
 const g=obj(best.t,true),nodes=[.2011285765488715,.6039210586255523,1.0083382710467235,1.4155278001981886,1.826741143603688,2.243391467761504,2.6671321245356174,3.0999705295864417,3.54444387315535,4.003908603861229,4.4830553570925185,4.988918968589944,5.533147151567496,6.138279220123935,6.863345293529892],weights=[.21799997181557731,.1580469532090207,.08278683671562181,.031111770183501242,.008295747557723292,.0015447073398660843,.00019651294398482605,.000016579981630673457,.0000008909088868621199,2.8821751540476512e-8,5.178459467189686e-10,4.573425871326197e-12,1.624080129972395e-14,1.585560944966282e-17,1.6408070081178292e-21],sig=x=>1/(1+Math.exp(-x));
 const cov=(a,b,za,zb)=>{let k=kernels(a,b,za,zb);return active.reduce((s,i,j)=>s+g.t[j]*k[i],0)};
 const pred=test.map((r,i)=>{let x=T[i],c=Float64Array.from(train,(a,j)=>cov(r,a,x[1],X[j][1])),mu=dot(x,g.beta)+dot(c,g.al),ci=solve(g.L,c,n),q=x.map((a,j)=>a-dot(c,g.U[j])),pv=cov(r,r,x[1],x[1])-dot(c,ci)+q.reduce((s,a,j)=>s+a*dot(g.Ai[j],q),0);if(pv< -1e-8)throw Error("negative var");let l=mu+Math.log(+r.effort_ratio),sd=Math.sqrt(2*Math.max(0,pv)),pr=nodes.reduce((s,u,j)=>s+weights[j]*(sig(l+sd*u)+sig(l-sd*u)),0);pr=Math.max(1e-12,Math.min(1-1e-12,pr));let y=+r.high/+r.records;return {forest:r.forest,condition:r.condition,species:r.species,known:train.some(a=>a.tip===r.tip),within: ["profile","canopy"].every((k,j)=>r[k]>=stats[j].min&&r[k]<=stats[j].max),y,p:pr,latent_mean:mu,latent_variance:pv,ce:-y*Math.log(pr)-(1-y)*Math.log1p(-pr),mae:Math.abs(y-pr)}});
 return {active,t:best.t,val:best.val,kkt:best.kkt,runs,gap,beta:Array.from(g.beta),stats,pred};
}
module.exports={prep,fit};
