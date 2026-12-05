// node prospective/integrated_3d_sdm/U6A_fit.cjs from repository root
const fs=require('fs'),crypto=require('crypto');
const pins={
  "field": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv",
    "e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
  ],
  "south": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/southern_tables.csv",
    "2bea0e78993fc2fefaf269cb7d14d02663ec6e2f"
  ],
  "salto": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_captures.csv",
    "a95e516c7bb4d636f90badce91aab150e71ffb05"
  ],
  "input": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_INPUT_20261205.json",
    "5de1ad8d9c84116a60469168f30d7e85d203c71d"
  ],
  "jdf": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json",
    "b55265000636c27c0385b86e3c3805ff57fc660c"
  ],
  "san": [
    "prospective/integrated_3d_sdm/U4A_san_rafael_counts.csv",
    "3ca2e6239f9cc21ccb23c3781c12c024090b729c"
  ]
};
const raw={};for(const [k,[p,h]] of Object.entries(pins)){const b=fs.readFileSync(p);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==h)throw Error('pin '+k);raw[k]=b.toString('utf8');}
function run(raw){
const sum=a=>a.reduce((s,v)=>s+v,0),avg=a=>sum(a)/a.length,dot=(a,b)=>{let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s},maxabs=a=>Math.max(0,...Array.from(a,Math.abs)),norm=s=>s.trim().toLowerCase().replace(/\s+/g,"_"),assert=(c,m)=>{if(!c)throw Error(m)};
function csv(s){let [h,...r]=s.trim().split(/\r?\n/).map(l=>l.split(","));return r.map(a=>{assert(a.length===h.length,"CSV");return Object.fromEntries(h.map((k,i)=>[k,a[i]]))})}
const F=JSON.parse(raw.jdf).full,I=JSON.parse(raw.input),names=F.species,ix=new Map(names.map((s,i)=>[s,i])),voucher=new Map(I.traits.map(x=>[x.species,+x.vouchers])),L=F.L,D=2+2*names.length;
const field=csv(raw.field),south=csv(raw.south),salto=csv(raw.salto),san=csv(raw.san);
const audit={fits:0,grad_max:0,grad_fd:0,prob_closure:0,pmf_closure:0,quadrature_refinement:0,zero_sigma_identity:0,atom_moments:0,train_target_overlap:0};
function group(a,f){const m=new Map();for(const x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m}
function records(sc){let R=[];function add(f,c,s,y,e,bands){if(!ix.has(s)||!(voucher.get(s)>=1)||sum(y)<sc.cut)return;assert(y.every(v=>Number.isInteger(v)&&v>=0)&&e.every(v=>v>0),"invalid observations");R.push({f,c,s,y,e,bands,n:sum(y)})}
for(const [f,bands] of Object.entries({Amana:[[0,3],[17,35]],Madre_Selva:[[.5,2.5],[12,20]],Mocoa:[[0,3],[10,20]]}))for(const r of field.filter(r=>r.method==="capture"&&r.forest===f)){if(norm(r.source_species)!==norm(r.species)||r.low===""||r.high==="")continue;assert(+r.low + +r.high===+r.records,"count margin");add(f,r.condition,r.species,[+r.low,+r.high],[1,+r.effort_ratio],bands)}
for(const r of south.filter(r=>r.forest==="Paranapiacaba"))add(r.forest,"pooled",r.species,[+r.low,+r.middle,+r.high],[1,1,1],[[0,3],[4,7],[8,12]]);
if(!sc.omit)for(const r of salto){assert(+r.effort_m2h_per_layer===52020,"effort");add("SaltoMorato","pooled",r.species,[+r.low,+r.middle,+r.high],[1,1,1],[[0,3],[4,8],[8,sc.cap]])}
const g=group(R,r=>r.f+"|"+r.c);R=R.filter(r=>g.get(r.f+"|"+r.c).length>=2);assert(new Set(R.map(r=>r.f+"|"+r.s)).size===R.length,"one panel per species-forest");assert(!R.some(r=>r.f==="SanRafael"),"target leakage");return R}
assert(san.length===29&&sum(san.map(r=>+r.table3_total))===448,"target margins");
const target=san.map(r=>{let y=["A","B","C","D"].map(k=>+r[k]);assert(sum(y)===+r.table3_total,"target row");return {f:"SanRafael",c:"pooled",s:norm(r.source_label),y,n:sum(y)}}).filter(r=>ix.has(r.s));
const grid=[0,.25,.5,1,1.5,2,3],gn=[-Math.sqrt(.6),0,Math.sqrt(.6)],gw=[5/9,8/9,5/9];
function atoms(sigma){if(!sigma)return [{shift:0,w:1,lw:0}];let a=[],c=1;for(let k=0;k<=8;k++){if(k)c=c*(9-k)/k;let w=c/256;a.push({shift:sigma*(k-4)/Math.sqrt(2),w,lw:Math.log(w)})}audit.atom_moments=Math.max(audit.atom_moments,Math.abs(sum(a.map(x=>x.w))-1),Math.abs(sum(a.map(x=>x.w*x.shift))),Math.abs(sum(a.map(x=>x.w*x.shift*x.shift))-sigma*sigma));return a}
function lse(v){let m=Math.max(...v);return m+Math.log(sum(Array.from(v,x=>Math.exp(x-m))))}
function prepare(r,model,refine=1){let X=[],t=[],offset=[],ranges=[],l=L[ix.get(r.s)];for(let k=0;k<r.bands.length;k++){let [a,b]=r.bands[k],start=X.length;for(let j=0;j<7;j++){let lo=Math.max(a,5*j),hi=Math.min(b,5*(j+1));if(hi<=lo)continue;for(let h=0;h<refine;h++){let x=lo+(hi-lo)*h/refine,z=lo+(hi-lo)*(h+1)/refine;for(let q=0;q<3;q++){let u=((x+z)/2+(z-x)/2*gn[q]-17.5)/10,v=u*u;t.push(u);X.push(model==="K"?Float64Array.from([u,v,...l.map(x=>x*u),...l.map(x=>x*v)]):new Float64Array(0));offset.push(Math.log((z-x)/2*gw[q]/(b-a)*r.e[k]));}}}assert(X.length>start,"empty layer");ranges.push([start,X.length]);}
return {r,X,t,offset,ranges}}
function panel(P,base,shift,gradient){let v=Float64Array.from(base,(x,i)=>x+shift*P.t[i]),a=P.ranges.map(([lo,hi])=>lse(v.slice(lo,hi))),den=lse(a),lp=a.map(x=>x-den),ll=dot(P.r.y,lp),deriv=gradient?new Float64Array(v.length):null;if(gradient)for(let k=0;k<a.length;k++){let rr=P.r.n*Math.exp(lp[k])-P.r.y[k],[lo,hi]=P.ranges[k];for(let i=lo;i<hi;i++)deriv[i]=rr*Math.exp(v[i]-a[k])}return {ll,lp,deriv}}
function makeObj(R,model,sigma){const P=R.map(r=>prepare(r,model)),fs=group(R,r=>r.f),A=atoms(sigma),d=model==="K"?D:0,w=R.map(r=>1/fs.size/fs.get(r.f).length);return function(b,gradient=true){let loss=.025*dot(b,b),g=Float64Array.from(b,x=>.05*x);for(let i=0;i<P.length;i++){let p=P[i],base=Float64Array.from(p.X,(x,j)=>dot(x,b)+p.offset[j]),ps=A.map(a=>panel(p,base,a.shift,gradient)),log=ps.map((x,k)=>x.ll+A[k].lw),z=lse(log),scale=w[i]/p.r.n;loss-=scale*z;if(gradient&&d){let ww=log.map(x=>Math.exp(x-z));for(let j=0;j<base.length;j++){let v=0;for(let a=0;a<A.length;a++)v+=ww[a]*ps[a].deriv[j];v*=scale;for(let q=0;q<d;q++)g[q]+=v*p.X[j][q]}}}return {loss,g}}}
function fit(R,model,sigma,check=false){let d=model==="K"?D:0,fn=makeObj(R,model,sigma),b=new Float64Array(d),a=fn(b),S=[],Y=[],rho=[];if(!d)return {coef:[],loss:a.loss,gradient:0};
if(check){let x=Float64Array.from(b,(_,i)=>-.1+.2*i/(d-1)),g=fn(x).g;for(let j=0;j<d;j+=5){let l=x.slice(),h=x.slice();l[j]-=1e-5;h[j]+=1e-5;audit.grad_fd=Math.max(audit.grad_fd,Math.abs((fn(h,false).loss-fn(l,false).loss)/2e-5-g[j]));}}
let it=0;for(;it<700&&maxabs(a.g)>1e-8;it++){let q=a.g.slice(),al=[];for(let j=S.length-1;j>=0;j--){al[j]=rho[j]*dot(S[j],q);for(let k=0;k<d;k++)q[k]-=al[j]*Y[j][k]}let h=S.length?dot(S.at(-1),Y.at(-1))/dot(Y.at(-1),Y.at(-1)):1;for(let k=0;k<d;k++)q[k]*=h;for(let j=0;j<S.length;j++){let be=rho[j]*dot(Y[j],q);for(let k=0;k<d;k++)q[k]+=S[j][k]*(al[j]-be)}for(let k=0;k<d;k++)q[k]=-q[k];let slope=dot(q,a.g);if(!(slope<0)){q=Float64Array.from(a.g,x=>-x);slope=-dot(a.g,a.g)}
let step=1,nb,next,ok=false;for(let k=0;k<45;k++){nb=Float64Array.from(b,(x,i)=>x+step*q[i]);next=fn(nb);if(next.loss<=a.loss+1e-4*step*slope+1e-15){ok=true;break}step*=.5}assert(ok,"line search");let s=Float64Array.from(b,(x,i)=>nb[i]-x),y=Float64Array.from(a.g,(x,i)=>next.g[i]-x),sy=dot(s,y);if(sy>1e-15){S.push(s);Y.push(y);rho.push(1/sy);if(S.length>12){S.shift();Y.shift();rho.shift()}}b=nb;a=next;}
let g=maxabs(a.g);audit.fits++;audit.grad_max=Math.max(audit.grad_max,g);assert(g<2e-5&&Number.isFinite(a.loss),"convergence "+g);return {coef:Array.from(b),loss:a.loss,gradient:g,iterations:it}}
function predict(r,model,b,sigma,refine=1){let P=prepare(r,model,refine),base=Float64Array.from(P.X,(x,i)=>dot(x,b)+P.offset[i]),A=atoms(sigma),ps=A.map(a=>panel(P,base,a.shift,false)),ll=lse(ps.map((p,i)=>p.ll+A[i].lw)),means=r.y.map((_,k)=>sum(A.map((a,i)=>a.w*Math.exp(ps[i].lp[k]))));let ce=-dot(r.y,means.map(Math.log))/r.n;audit.prob_closure=Math.max(audit.prob_closure,Math.abs(sum(means)-1));if(!sigma)audit.zero_sigma_identity=Math.max(audit.zero_sigma_identity,Math.abs(ce+ll/r.n));return {loss:-ll/r.n,ce,tv:sum(means.map((v,i)=>Math.abs(v-r.y[i]/r.n)))/2,means,lp:ps.map(x=>x.lp),A}}
const lf=[0];for(let i=1;i<=5000;i++)lf.push(lf[i-1]+Math.log(i));
function intervals(r,p){return r.y.map((obs,k)=>{let pmf=new Float64Array(r.n+1);for(let j=0;j<p.A.length;j++){let v=Math.exp(p.lp[j][k]);for(let x=0;x<=r.n;x++)pmf[x]+=p.A[j].w*(v<=0?(x===0?1:0):v>=1?(x===r.n?1:0):Math.exp(lf[r.n]-lf[x]-lf[r.n-x]+x*Math.log(v)+(r.n-x)*Math.log1p(-v)))}let z=sum(pmf),c=0,lo=-1,hi=r.n;audit.pmf_closure=Math.max(audit.pmf_closure,Math.abs(z-1));for(let x=0;x<=r.n;x++){c+=pmf[x]/z;if(lo<0&&c>=.05)lo=x;if(c>=.95){hi=x;break}}return {lo,hi,covered:obs>=lo&&obs<=hi?1:0,width:(hi-lo)/r.n}})}
const geometries={methods:[[.5,3],[3,5.5],[5.5,8],[8,10.5]],table4:[[0,2.5],[2.5,5],[5,7.5],[7.5,10]]};
const settings=[{id:"primary",cut:5,cap:25},{id:"salto15",cut:5,cap:15},{id:"salto35",cut:5,cap:35},{id:"omit_salto",cut:5,cap:25,omit:true},{id:"count10",cut:10,cap:25}];let training=[],results=[];
for(let sc of settings){let R=records(sc),forest=group(R,r=>r.f),n=sum(R.map(r=>r.n)),taxa=new Set(R.map(r=>r.s)).size;if(sc.id==="primary")assert(R.length===36&&n===1197&&taxa===21&&forest.size===5,"primary roster");
let ff=grid.map(s=>fit(R,"F",s)),kk=grid.map(s=>fit(R,"K",s,sc.id==="primary"&&(s===0||s===1)));let pick=a=>a.reduce((i,x,j)=>x.loss<a[i].loss-1e-13?j:i,0),fi=pick(ff),ki=pick(kk);
let models={F0:{model:"F",b:[],sigma:0},Fmix:{model:"F",b:[],sigma:grid[fi]},K0:{model:"K",b:kk[0].coef,sigma:0},Kmix:{model:"K",b:kk[ki].coef,sigma:grid[ki]}};
training.push({setting:sc.id,rows:R.length,captures:n,taxa,forests:forest.size,forest_support:[...forest].map(([f,a])=>({f,rows:a.length,captures:sum(a.map(r=>r.n))})),F_objectives:ff.map(x=>x.loss),K_objectives:kk.map(x=>x.loss),models,all_K_fits:kk});
for(let cut of sc.id==="primary"?[1,5,10]:[5])for(const [geometry,bands] of Object.entries(geometries))for(let effort of [.5,1,2]){
let rows=target.filter(r=>r.n>=cut).map(r=>({...r,bands,e:[1,1,effort,effort]}));assert(rows.length>0,"target empty");let details=rows.map(r=>{let pred={};for(const [m,f] of Object.entries(models)){let p=predict(r,f.model,f.b,f.sigma),fine=predict(r,f.model,f.b,f.sigma,32);audit.quadrature_refinement=Math.max(audit.quadrature_refinement,...p.means.map((x,i)=>Math.abs(x-fine.means[i])));let int=intervals(r,p);pred[m]={loss:p.loss,ce:p.ce,tv:p.tv,means:p.means,intervals:int,coverage:avg(int.map(x=>x.covered)),width:avg(int.map(x=>x.width))}}return {species:r.s,n:r.n,counts:r.y,models:pred}});
const N=sum(rows.map(r=>r.n));let scores=Object.fromEntries(Object.keys(models).map(m=>[m,Object.fromEntries(["loss","ce","tv","coverage","width"].flatMap(k=>[[k,avg(details.map(r=>r.models[m][k]))],[k+"_count_weighted",sum(details.map(r=>r.n*r.models[m][k]))/N]]))]));results.push({setting:sc.id,cut,geometry,effort,rows:rows.length,captures:N,scores,details});
}
}
// Direct multinomial mixture normalization with n=3, four strata
let f=training[0].models.Kmix,r={...target[0],bands:geometries.methods,e:[1,1,1,1],n:3},pm=0;for(let a=0;a<=3;a++)for(let b=0;b<=3-a;b++)for(let c=0;c<=3-a-b;c++){let y=[a,b,c,3-a-b-c],p=predict({...r,y},f.model,f.b,f.sigma);pm+=Math.exp(lf[3]-sum(y.map(x=>lf[x]))-3*p.loss)}audit.pmf_closure=Math.max(audit.pmf_closure,Math.abs(pm-1));
assert(audit.grad_fd<1e-7&&audit.prob_closure<1e-10&&audit.pmf_closure<1e-8&&audit.zero_sigma_identity<1e-10,"numerics");
return {status:"EXPLORATORY_SAMPLED_COUNT_TRANSFER_NO_ATLAS",grid,training,results,audit,notes:"San Rafael already inspected; target not used to fit or tune. Conditional on observed n, sampled intervals and hypothetical effort. No vegetation model J, no whole-height use or true detection."};
}
console.log(JSON.stringify(run(raw),null,2));
