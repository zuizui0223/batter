function spine(inputs, cohort, draw=0) {
 const {field,digit,call,site,canopy,diet,names,K}=inputs;
 const parse=s=>{const [h,...rs]=s.trim().split(/\r?\n/).map(x=>x.split(","));return rs.map(r=>{if(r.length!==h.length)throw Error("CSV shape");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})};
 const uniq=a=>[...new Set(a)], mean=a=>a.reduce((s,x)=>s+x,0)/a.length, variance=a=>{let m=mean(a);return mean(a.map(x=>(x-m)**2))}, cov=(a,b)=>{let x=mean(a),y=mean(b);return mean(a.map((v,i)=>(v-x)*(b[i]-y)))}, dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 const groups=rows=>Object.values(Object.groupBy(rows,r=>r.forest+"|"+r.condition)).filter(x=>x.length>=2).flat();
 const ni=new Map(names.map((x,i)=>[x,i])), D=new Map(parse(digit).filter(r=>r.flag==="ok"&&+r.FL>0&&+r.LD3>0&&+r.LD5>0).map(r=>[r.species,r])), A=new Map(parse(call).map(r=>[r.species,r])), S=new Map(parse(site).filter(r=>r.containing_complete==="True"&&r.profile!==""&&Number.isFinite(+r.profile)).map(r=>[r.forest,+r.profile])), C=new Map(parse(canopy).filter(r=>r.canopy!==""&&Number.isFinite(+r.canopy)).map(r=>[r.forest,+r.canopy])), T=new Map(parse(diet).map(r=>[r.species,r]));
 let all=groups(parse(field).filter(r=>r.method==="capture"&&+r.records>=5&&r.tree_match==="True"&&ni.has(r.species)&&r.forest!=="PedrasGrandes"&&r.low!==""&&r.high!==""&&+r.effort_ratio>0));
 if(all.length!==231||uniq(all.map(r=>r.species)).length!==89)throw Error("full roster");
 let rows=groups(all.filter(r=>C.has(r.forest)&&S.has(r.forest)));
 if(rows.length!==194||uniq(rows.map(r=>r.species)).length!==72)throw Error("context roster");
 const logpos=x=>+x>0?Math.log(+x):null;
 const dietkeys=["det_inv","det_vend","det_vect","det_vfish","det_vunk","det_scav","det_fruit","det_nect","det_seed","det_plantother"];
 const plantkeys=["det_fruit","det_nect","det_seed","det_plantother"];
 function rawTraits(s){const d=D.get(s),a=A.get(s),t=T.get(s);const ok=t&&t.flag==="False"&&dietkeys.every(k=>t[k]!==""&&Number.isFinite(+t[k])&&+t[k]>=0)&&Math.abs(dietkeys.reduce((v,k)=>v+ +t[k],0)-100)<1e-6;
 return [d?Math.log(+d.FL):null,logpos(a?.["aspect.ratio"]),logpos(a?.["peak.f"]),d?Math.log(+d.LD3/+d.FL):null,d?Math.log(+d.LD5/+d.FL):null,t&&t.flag==="False"?logpos(t.adult_mass_g):null,ok?plantkeys.reduce((v,k)=>v+ +t[k],0)/100:null]}
 const traits=new Map(uniq(rows.map(r=>r.species)).map(s=>[s,rawTraits(s)]));
 if(cohort==="measured"||cohort==="diet")rows=groups(rows.filter(r=>traits.get(r.species).slice(0,cohort==="diet"?7:5).every(x=>x!==null)));
 const sp=uniq(rows.map(r=>r.species)).sort(),fs=uniq(rows.map(r=>r.forest)).sort(); const n=rows.length;
 const pTrait=cohort==="diet"?7:5;
 if(cohort==="measured"&&(sp.length!==29||n!==94))throw Error("measured roster");
 const observed=Array.from({length:pTrait},(_,i)=>sp.filter(s=>traits.get(s)[i]!==null).length);
 const Kij=(a,b)=>K[ni.get(a)][ni.get(b)];
 function chol(A,n){let l=new Float64Array(n*n);for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let s=A[i*n+j];for(let k=0;k<j;k++)s-=l[i*n+k]*l[j*n+k];if(i===j){if(!(s>1e-13))throw Error("non-PD "+s);l[i*n+j]=Math.sqrt(s)}else l[i*n+j]=s/l[j*n+j]}return l}
 function solve(l,b,n){let x=Float64Array.from(b);for(let i=0;i<n;i++){let s=x[i];for(let j=0;j<i;j++)s-=l[i*n+j]*x[j];x[i]=s/l[i*n+i]}for(let i=n-1;i>=0;i--){let s=x[i];for(let j=i+1;j<n;j++)s-=l[j*n+i]*x[j];x[i]=s/l[i*n+i]}return x}
 function logdet(l,n){let s=0;for(let i=0;i<n;i++)s+=2*Math.log(l[i*n+i]);return s}
 let rng=(15373+draw*18397)>>>0;
 function uniform(){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return ((rng>>>0)+.5)/4294967296}
 const normal=()=>Math.sqrt(-2*Math.log(uniform()))*Math.cos(2*Math.PI*uniform());
 let imp=[];
 if(cohort==="imputed")for(let k=0;k<pTrait;k++){
   const o=sp.filter(s=>traits.get(s)[k]!==null), m=sp.filter(s=>traits.get(s)[k]===null);if(!m.length)continue;
   let no=o.length,M=Float64Array.from({length:no*no},(_,i)=>Kij(o[Math.floor(i/no)],o[i%no])+(Math.floor(i/no)===i%no?.1:0)),L=chol(M,no),y=Float64Array.from(o,s=>traits.get(s)[k]),one=new Float64Array(no).fill(1),ci1=solve(L,one,no),ciy=solve(L,y,no),mu=dot(one,ciy)/dot(one,ci1),res=y.map(v=>v-mu),alpha=solve(L,res,no),scale=dot(res,alpha)/(no-1);
   let ks=m.map(s=>Float64Array.from(o,t=>Kij(s,t))),u=ks.map(x=>solve(L,x,no)),means=ks.map(x=>mu+dot(x,alpha));
   if(draw){let nm=m.length,Q=Float64Array.from({length:nm*nm},(_,z)=>{let i=Math.floor(z/nm),j=z%nm;return scale*(Kij(m[i],m[j])-dot(ks[i],u[j])+(i===j?.1:0)+(1-dot(ks[i],ci1))*(1-dot(ks[j],ci1))/dot(one,ci1))}),ql=chol(Q,nm),z=m.map(normal);means=means.map((v,i)=>v+dot(ql.subarray(i*nm,(i+1)*nm),z))}
   m.forEach((s,i)=>traits.get(s)[k]=means[i]);
   imp.push({k,observed:no,missing:m.length,scale,imputed_min:Math.min(...means),imputed_max:Math.max(...means)});
 }
 const std=vals=>{let m=mean(vals),sd=Math.sqrt(variance(vals));if(!(sd>0))throw Error("zero variance");return [m,sd]};
 const tstd=Array.from({length:pTrait},(_,i)=>std(sp.map(s=>traits.get(s)[i]))),tZ=new Map(sp.map(s=>[s,traits.get(s).slice(0,pTrait).map((v,i)=>(v-tstd[i][0])/tstd[i][1])]));
 const cz=std(fs.map(f=>C.get(f))),sz=std(fs.map(f=>S.get(f))),fz=new Map(fs.map(f=>[f,[(C.get(f)-cz[0])/cz[1],(S.get(f)-sz[0])/sz[1]]]));
 const namesX=["intercept","logFL","logAR","logPF","logD3_FL","logD5_FL","canopy","profile","AR_canopy","D3_canopy","D5_canopy","PF_profile","logMass","plantDiet","plant_canopy"];
 const feature=(s,f)=>{let t=tZ.get(s),[c,g]=fz.get(f),[fl,ar,pf,d3,d5,m,pl]=t;return [1,fl,ar,pf,d3,d5,c,g,ar*c,d3*c,d5*c,pf*g,m,pl,pl*c]};
 const ys=[],vs=[];
 for(let r of rows){if(+r.low+ +r.high!==+r.records)throw Error("count mismatch");let nn=Math.min(30,+r.records),h=nn*+r.high/+r.records+.5,l=nn*+r.low/+r.records+.5;ys.push(Math.log(h/l/+r.effort_ratio));vs.push(1/h+1/l)}
 const y=Float64Array.from(ys),v=Float64Array.from(vs);
 const kernels=Array.from({length:5},(_,k)=>Float64Array.from({length:n*n},(_,z)=>{let a=rows[Math.floor(z/n)],b=rows[z%n],s=+(a.species===b.species),f=+(a.forest===b.forest),t=Kij(a.species,b.species);return [t,s,f,s*f,t*f][k]}));
 function fitModel(cols){
   let p=cols.length,X=cols.map(k=>Float64Array.from(rows,r=>feature(r.species,r.forest)[k]));
   function obj(t,detail=false){
    let c=new Float64Array(n*n);for(let k=0;k<5;k++)if(t[k])for(let z=0;z<c.length;z++)c[z]+=t[k]*kernels[k][z];for(let i=0;i<n;i++)c[i*n+i]+=v[i];
    let l=chol(c,n),cy=solve(l,y,n),U=X.map(x=>solve(l,x,n)),A=Float64Array.from({length:p*p},(_,z)=>dot(X[Math.floor(z/p)],U[z%p])),b=X.map(x=>dot(x,cy)),la=chol(A,p),beta=solve(la,b,p),al=cy.map((x,i)=>x-U.reduce((s,u,j)=>s+u[i]*beta[j],0)),val=.5*(logdet(l,n)+logdet(la,p)+dot(y,al));
    let Ai=Array.from({length:p},(_,j)=>solve(la,Float64Array.from({length:p},(_,i)=>+(i===j)),p));
    if(detail){let diag=Ai.map((u,i)=>u[i]);return {val,beta:Array.from(beta),conditional_se:diag.map(Math.sqrt),design_p:p,design_chol_min:Math.min(...Array.from({length:p},(_,i)=>la[i*p+i]))}}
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
   let runs=[fit([1,.3,.3,.3,.3]),fit([.2,.7,.7,.7,.7])],best=runs.reduce((a,b)=>a.val<b.val?a:b),gap=Math.abs(runs[0].val-runs[1].val),d=obj(best.t,true);
   let beta=new Array(15).fill(0);cols.forEach((k,i)=>beta[k]=d.beta[i]);
   const fixed=sp.flatMap(s=>fs.map(f=>feature(s,f)));
   const comp=ks=>fixed.map(x=>ks.reduce((z,k)=>z+((beta[k]===0)?0:beta[k]*x[k]),0));
   const base=comp([1,2,3,4,5,12,13]),env=comp([6,7]),inter=comp([8,9,10,11,14]),tot=base.map((x,i)=>x+env[i]+inter[i]),V=[variance(base),variance(env),variance(inter)],cross=variance(tot)-V.reduce((s,x)=>s+x,0);
   const attrib={baseline:Object.fromEntries(Object.entries({size:[1],wing_AR:[2],digits:[4,5],voice:[3],mass:[12],plant_diet:[13]}).map(([k,a])=>[k,cov(comp(a),base)])),context:Object.fromEntries(Object.entries({canopy:[6],foliage:[7],AR_canopy:[8],digits_canopy:[9,10],voice_foliage:[11],diet_canopy:[14]}).map(([k,a])=>[k,cov(comp(a),a[0]<8?env:inter)]))};
   const den=V.reduce((s,x)=>s+x,0)+best.t.reduce((s,x)=>s+x,0);
   return {columns:cols.map(k=>namesX[k]),coefficients:Object.fromEntries(cols.map((k,i)=>[namesX[k],d.beta[i]])),conditional_se:Object.fromEntries(cols.map((k,i)=>[namesX[k],d.conditional_se[i]])),variances:{phylogeny:best.t[0],species:best.t[1],forest:best.t[2],species_forest:best.t[3],phylo_forest:best.t[4],fixed_base:V[0],fixed_env:V[1],fixed_interaction:V[2]},shares:{baseline:(V[0]+best.t[0]+best.t[1])/den,context:(V[1]+V[2]+best.t[2]+best.t[4])/den,residual:best.t[3]/den},den,cross,attrib,converged:best.kkt<=1e-4&&gap<=1e-5,gap,kkt:best.kkt,runs,design_chol_min:d.design_chol_min};
 }
 let models=cohort==="diet"?{M2:[0,1,2,3,4,5,6,7,8,9,10,11],M3:Array.from({length:15},(_,i)=>i)}:draw?{M2:Array.from({length:12},(_,i)=>i)}:{M0:[0],M1:[0,1,2,3,4,5],M2:Array.from({length:12},(_,i)=>i)};
 let out={cohort,draw,rows:n,taxa:sp.length,forests:fs.length,forest_names:fs,species:sp,observed,imputation:imp,tstd,cz,sz,models:{}};
 for(let [m,cols] of Object.entries(models))out.models[m]=fitModel(cols);
 return out;
}
module.exports=spine;
