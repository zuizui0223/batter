function transfer(j,split,only=null){
const uniq=a=>[...new Set(a)],mean=a=>a.reduce((s,x)=>s+x,0)/a.length,dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const T=new Map(j.traits.map(t=>[t.species,[Math.log(t.FL),Math.log(t.AR),Math.log(t.PF),Math.log(t.LD3/t.FL),Math.log(t.LD5/t.FL)]])),S=new Map(j.sites.map(s=>[s.forest,[s.canopy,s.profile]])),ix=new Map(j.traits.map((t,i)=>[t.species,i])),Kij=(a,b)=>j.K_triangle[Math.max(ix.get(a),ix.get(b))][Math.min(ix.get(a),ix.get(b))],gen=s=>s.split("_")[0];
const rows=j.rows.map((r,i)=>({...r,id:i}));const keys=uniq(rows.map(r=>split==="strict"?r.forest+"|"+gen(r.species):split==="source"?r.source:r.forest));let out=[];
 function chol(A,n){let l=new Float64Array(n*n);for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let s=A[i*n+j];for(let k=0;k<j;k++)s-=l[i*n+k]*l[j*n+k];if(i===j){if(!(s>1e-13))throw Error("non-PD "+s);l[i*n+j]=Math.sqrt(s)}else l[i*n+j]=s/l[j*n+j]}return l}
 function solve(l,b,n){let x=Float64Array.from(b);for(let i=0;i<n;i++){let s=x[i];for(let j=0;j<i;j++)s-=l[i*n+j]*x[j];x[i]=s/l[i*n+i]}for(let i=n-1;i>=0;i--){let s=x[i];for(let j=i+1;j<n;j++)s-=l[j*n+i]*x[j];x[i]=s/l[i*n+i]}return x}
 function logdet(l,n){let s=0;for(let i=0;i<n;i++)s+=2*Math.log(l[i*n+i]);return s}

for(const key of keys){if(only!==null&&!only.includes(key))continue;let test=rows.filter(r=>(split==="strict"?r.forest+"|"+gen(r.species):split==="source"?r.source:r.forest)===key),train=rows.filter(r=>split==="strict"?r.forest!==test[0].forest&&gen(r.species)!==gen(test[0].species):split==="source"?r.source!==key:r.forest!==key);
let sp=uniq(train.map(r=>r.species)),fs=uniq(train.map(r=>r.forest)),n=train.length,ng=uniq(sp.map(gen)).length;
if(fs.length<5||sp.length<12||ng<8||n<24){out.push({key,stop:"support",n,test:test.map(r=>r.id)});continue}
const std=a=>{let m=mean(a),sd=Math.sqrt(mean(a.map(x=>(x-m)**2)));if(!(sd>0))throw Error("zero sd");return [m,sd]},ts=Array.from({length:5},(_,i)=>std(sp.map(s=>T.get(s)[i]))),es=[0,1].map(i=>std(fs.map(f=>S.get(f)[i]))),z=(x,a)=>(x-a[0])/a[1];
const feature=(s,f)=>{let [fl,ar,pf,d3,d5]=T.get(s).map((x,i)=>z(x,ts[i])),[c,g]=S.get(f).map((x,i)=>z(x,es[i]));return [1,fl,ar,pf,d3,d5,c,g,ar*c,d3*c,d5*c,pf*g]};
const kv=(a,b)=>{let s=+(a.species===b.species),f=+(a.forest===b.forest),t=Kij(a.species,b.species);return [t,s,f,s*f,t*f]};
const y=Float64Array.from(train,r=>{let n=Math.min(30,r.low+r.high);return Math.log((n*r.high/(r.low+r.high)+.5)/(n*r.low/(r.low+r.high)+.5)/r.effort_ratio)}),v=Float64Array.from(train,r=>{let n=Math.min(30,r.low+r.high);return 1/(n*r.high/(r.low+r.high)+.5)+1/(n*r.low/(r.low+r.high)+.5)}),kernels=Array.from({length:5},(_,k)=>Float64Array.from({length:n*n},(_,i)=>kv(train[Math.floor(i/n)],train[i%n])[k]));
 function fitModel(cols,common=false){
   let p=cols.length,X=cols.map(k=>Float64Array.from(train,r=>feature(r.species,r.forest)[k]));
   function obj(t,detail=false){
    let c=new Float64Array(n*n);for(let k=0;k<5;k++)if(t[k])for(let z=0;z<c.length;z++)c[z]+=t[k]*kernels[k][z];for(let i=0;i<n;i++)c[i*n+i]+=v[i];
    let l=chol(c,n),cy=solve(l,y,n),U=X.map(x=>solve(l,x,n)),A=Float64Array.from({length:p*p},(_,z)=>dot(X[Math.floor(z/p)],U[z%p])),b=X.map(x=>dot(x,cy)),la=chol(A,p),beta=solve(la,b,p),al=cy.map((x,i)=>x-U.reduce((s,u,j)=>s+u[i]*beta[j],0)),val=.5*(logdet(l,n)+logdet(la,p)+dot(y,al));
    let Ai=Array.from({length:p},(_,j)=>solve(la,Float64Array.from({length:p},(_,i)=>+(i===j)),p));
    if(detail){let diag=Ai.map((u,i)=>u[i]);return {val,beta:Array.from(beta),conditional_se:diag.map(Math.sqrt),al,l,U,Ai,design_p:p,design_chol_min:Math.min(...Array.from({length:p},(_,i)=>la[i*p+i]))}}
    let UA=Array.from({length:p},(_,a)=>Float64Array.from({length:n},(_,i)=>Ai[a].reduce((s,w,b)=>s+w*U[b][i],0)));
    let grad=new Float64Array(5),unit=new Float64Array(n);
    for(let j=0;j<n;j++){unit[j]=1;let x=solve(l,unit,n);unit[j]=0;for(let i=0;i<n;i++){let s=x[i]-al[i]*al[j];for(let a=0;a<p;a++)s-=UA[a][i]*U[a][j];let z=i*n+j;for(let k=0;k<5;k++)grad[k]+=.5*kernels[k][z]*s}}
    return {val,grad:Array.from(grad)};
   }
   function fit(start){let x=Array.from(start),s=obj(x),m=x.length,H=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j)*.1)),it=0;
    for(;it<250;it++){let pg=s.grad.map((g,i)=>x[i]<1e-10?Math.min(g,0):g),err=Math.max(...pg.map(Math.abs));if(err<2e-6)break;let dir=H.map((h,i)=>x[i]<1e-10&&s.grad[i]>0?0:-dot(h,pg));for(let i=0;i<m;i++)if(x[i]<1e-10&&dir[i]<0)dir[i]=0;if(dot(dir,s.grad)>=-1e-15)dir=pg.map(x=>-.05*x);
     let a=1,q,t,dx;for(let ls=0;ls<40;ls++){t=x.map((v,i)=>Math.max(0,v+a*dir[i]));dx=t.map((v,i)=>v-x[i]);if(Math.max(...dx.map(Math.abs))<1e-13){a*=.5;continue}q=obj(t);if(q.val<=s.val+1e-4*dot(dx,s.grad)+1e-13)break;q=null;a*=.5}
     if(!q){H=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j)*.02));dir=pg.map(x=>-.001*x);t=x.map((v,i)=>Math.max(0,v+dir[i]));dx=t.map((v,i)=>v-x[i]);q=obj(t);if(q.val>s.val+1e-10)break}
     let yy=q.grad.map((v,i)=>v-s.grad[i]),sy=dot(dx,yy);if(sy>1e-12){let Hy=H.map(h=>dot(h,yy)),yh=dot(yy,Hy);H=H.map((h,i)=>h.map((v,j)=>v+(sy+yh)*dx[i]*dx[j]/(sy*sy)-(Hy[i]*dx[j]+dx[i]*Hy[j])/sy))}else H=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j)*.05));x=t;s=q}
    return {t:x,val:s.val,grad:s.grad,kkt:Math.max(...s.grad.map((g,i)=>Math.abs(x[i]<1e-8?Math.min(g,0):g))),it}}
   let runs=common?[{t:[0,0,0,0,0],val:obj([0,0,0,0,0]).val,kkt:0},{t:[0,0,0,0,0],val:obj([0,0,0,0,0]).val,kkt:0}]:[fit([1,.3,.3,.3,.3]),fit([.2,.7,.7,.7,.7])],best=runs.reduce((a,b)=>a.val<b.val?a:b),gap=Math.abs(runs[0].val-runs[1].val),d=obj(best.t,true);
return {best,gap,d,cols};}
try{let models=[fitModel([0],true),fitModel([0]),fitModel([0,1,2,3,4,5]),fitModel(Array.from({length:12},(_,i)=>i))];if(models.some(m=>m.best.kkt>1e-4||m.gap>1e-5)){out.push({key,stop:"convergence",test:test.map(r=>r.id),diagnostics:models.map(m=>[m.best.kkt,m.gap])});continue}
let pred=test.map(r=>{let probs=models.map(({best,d,cols})=>{let x=cols.map(i=>feature(r.species,r.forest)[i]),k=Float64Array.from(train,a=>dot(kv(a,r),best.t)),ci=solve(d.l,k,n),u=x.map((v,i)=>v-dot(d.U[i],k)),mu=dot(x,d.beta)+dot(k,d.al)+Math.log(r.effort_ratio),va=Math.max(0,best.t.reduce((s,x)=>s+x,0)-dot(k,ci)+dot(u,d.Ai.map(a=>dot(a,u))));let p=0;for(let i=0;i<81;i++){let z=-8+i*.2;p+=Math.exp(-z*z/2)/Math.sqrt(2*Math.PI)*.2/(1+Math.exp(-mu-Math.sqrt(va)*z))}return Math.min(1-1e-12,Math.max(1e-12,p))});return {id:r.id,forest:r.forest,species:r.species,source:r.source,high:r.high,low:r.low,probs}});out.push({key,n,pred,diagnostics:models.map(m=>[m.best.kkt,m.gap])})}catch(e){out.push({key,stop:String(e),test:test.map(r=>r.id)})}
}return {split,keys,out};}
module.exports=transfer;