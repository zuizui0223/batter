// G26 same observed-q conditional weight test, not atlas validation.
const {execFileSync}=require('child_process');
const refs=["94b1334d436930e0075c178aa8827f2cea8f442e","2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645","d2c5cd72950225e32e5fd27b936d37399b3d9524"],paths=["manuscripts/forest_structure_resources/HORIZONTAL_INTENSITY_INTAKE_20261211.json","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/traits.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json"];
const run=function run(intake,traitcsv,jdf){
 const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,grp=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 let checks=0,maxError=0;function eq(a,b,tol=1e-9){let e=Math.abs(a-b);checks++;maxError=Math.max(e,maxError);if(!Number.isFinite(e)||e>tol)throw Error("check "+a+" "+b)}
 function csv(s){let [h,...ls]=s.trim().split(/\r?\n/).map(l=>l.split(","));return ls.map(l=>{if(l.length!==h.length)throw Error("csv");return Object.fromEntries(h.map((k,i)=>[k,l[i]]))})}
 const raw=JSON.parse(intake).rows;
 const t=csv(traitcsv).filter(r=>r.flag==="False"&&+r.AR>0&&+r.PF>0),logs=t.map(r=>[Math.log(+r.AR),Math.log(+r.PF)]),mu=[0,1].map(i=>mean(logs.map(x=>x[i]))),sd=[0,1].map(i=>Math.sqrt(mean(logs.map(x=>(x[i]-mu[i])**2))));
 const maps={all:null,AR_PF:new Map(t.map((r,i)=>[r.species,{AR:[(logs[i][0]-mu[0])/sd[0]],PF:[(logs[i][1]-mu[1])/sd[1]]}])),digit_PF:new Map(Object.entries(JSON.parse(jdf).full.scaled).map(([s,v])=>{if(v.length!==5||!v.every(Number.isFinite))throw Error("digit");return [s,{digit:[v[3],v[4]],PF:[v[1]]}]}))};
 const axes={all:[],AR_PF:["AR","PF"],digit_PF:["digit","PF"]};
 function normalize(a){let s=sum(a);if(!(s>0))throw Error("zero weights");let z=a.map(x=>x/s);eq(sum(z),1);return z}
 const tv=(p,q)=>.5*sum(p.map((x,i)=>Math.abs(x-q[i])));
 function kl(p,q){let k=sum(p.map((x,i)=>x>0?x*Math.log(x/q[i]):0));if(k< -1e-10)throw Error("KL");return k}
 function rank(p,q){let n=0,s=0;for(let i=0;i<p.length;i++)for(let j=0;j<i;j++){let a=p[i]-p[j],b=q[i]-q[j];if(Math.abs(a)<1e-12)continue;s+=Math.abs(b)<1e-12?.5:+(a*b>0);n++}return n?s/n:.5}
 function F(w,q,x){let m=sum(w.map((v,i)=>v*q[i])),dim=x[0].length,center=x[0].map((_,j)=>sum(w.map((v,i)=>v*x[i][j])));eq(sum(w),1);let V=sum(w.map((v,i)=>v*sum(x[i].map((z,j)=>(z-center[j])**2))));if(m<1e-14||m>1-1e-14||V<1e-14)return 0;let cv=center.map((c,j)=>sum(w.map((v,i)=>v*(q[i]-m)*(x[i][j]-c)))),f=sum(cv.map(z=>z*z))/(m*(1-m)*V);
 let hi=center.map((_,j)=>sum(w.map((v,i)=>v*q[i]*x[i][j]))/m),lo=center.map((_,j)=>sum(w.map((v,i)=>v*(1-q[i])*x[i][j]))/(1-m));eq(f,m*(1-m)*sum(hi.map((v,j)=>(v-lo[j])**2))/V);if(f< -1e-10||f>1+1e-9)throw Error("F");return f}
 function prepare(cut,pseudo,omit,type){
   let rows=raw.filter(r=>r.status==="matched"&&r.H>0&&r.H<=1&&Array.isArray(r.e)&&r.e.length===2&&r.e.every(e=>Number.isFinite(e)&&e>0)&&Number.isInteger(r.low)&&Number.isInteger(r.high)&&r.low>=0&&r.high>=0&&r.low+r.high>=cut&&!omit.includes(r.forest)&&(!maps[type]||maps[type].has(r.species))).map(r=>{let lo=(r.low+pseudo)/r.e[0],hi=(r.high+pseudo)/r.e[1];return {...r,I:lo+hi,q:hi/(lo+hi)}})
   let panels=[...grp(rows,r=>r.panel)].map(([panel,rs])=>{if(new Set(rs.map(r=>r.species)).size!==rs.length)throw Error("duplicate");return {panel,forest:rs[0].forest,rows:new Map(rs.map(r=>[r.species,r]))}});return panels
 }
 function weights(panel,roster,donors=null){let rs=roster.map(s=>panel.rows.get(s));let O=normalize(rs.map(r=>r.I)),H=normalize(rs.map(r=>r.H)),U=roster.map(()=>1/roster.length),q=rs.map(r=>r.q);let w={O,H,U};if(donors)w.W=normalize(roster.map(s=>Math.exp(donors.get(s))));return {w,q}}
 function score(panel,roster,type,donors=null){
   let {w,q}=weights(panel,roster,donors),z={panel:panel.panel,forest:panel.forest,roster,n:roster.length,records:sum(roster.map(s=>{let r=panel.rows.get(s);return r.low+r.high})),observed:{},pred:{},composition:{}};
   let metrics=(w,q)=>{let r={upper:sum(w.map((v,i)=>v*q[i]))};for(let ax of axes[type])r[ax]=F(w,q,roster.map(s=>maps[type].get(s)[ax]));return r}
   z.observed=metrics(w.O,q);
   for(let m of Object.keys(w).filter(m=>m!=="O")){let r=metrics(w[m],q);z.pred[m]=Object.fromEntries(Object.keys(r).map(k=>[k,{val:r[k],ae:Math.abs(r[k]-z.observed[k]),bias:r[k]-z.observed[k]}]));z.composition[m]={KL:kl(w.O,w[m]),TV:tv(w.O,w[m]),rank:rank(w.O,w[m])}}
   return z
 }
 const flat=z=>{let a={};for(let [m,v] of Object.entries(z.composition))for(let [k,x] of Object.entries(v))a[m+"_"+k]=x;for(let [m,v] of Object.entries(z.pred))for(let [k,x] of Object.entries(v))for(let n of ["ae","bias"])a[m+"_"+k+"_"+n]=x[n];return a};
 function ag(a){return Object.fromEntries(Object.keys(a[0]).map(k=>[k,mean(a.map(x=>x[k]))]))}
 function aggregate(rows,flatten,mode="panel"){
   if(!rows.length)return {forests:0,panels:0,taxa:0};
   let forestRows;
   if(mode==="pair"){
    let ps=[...grp(rows,r=>[r.fa,r.fb].sort().join("|"))].map(([k,v])=>({fa:v[0].fa,fb:v[0].fb,score:ag(v.map(flatten))}));
    forestRows=[...new Set(rows.flatMap(r=>[r.fa,r.fb]))].map(f=>({forest:f,score:ag(ps.filter(r=>r.fa===f||r.fb===f).map(r=>r.score))}))
   }else forestRows=[...grp(rows,r=>r.forest)].map(([f,v])=>({forest:f,score:ag(v.map(flatten))}));
   let score=ag(forestRows.map(r=>r.score)),comp={};for(let key of Object.keys(score).filter(k=>k.startsWith("U_")&&!k.endsWith("_bias"))){
    let metric=key.slice(2),modes=["H","W"].filter(m=>m+"_"+metric in score);
    for(let m of modes){let g=forestRows.map(r=>(metric==="rank"?1:-1)*(r.score[m+"_"+metric]-r.score[key]));
     comp[m+"_vs_U_"+metric]={gain:mean(g),wins:g.filter(x=>x>1e-12).length,delete_min:g.length>1?Math.min(...g.map((_,i)=>mean(g.filter((_,j)=>i!==j)))):null,delete_max:g.length>1?Math.max(...g.map((_,i)=>mean(g.filter((_,j)=>i!==j)))):null};
    }
   }
   return {forests:forestRows.length,panels:rows.length,forestpairs:mode==="pair"?new Set(rows.map(r=>[r.fa,r.fb].sort().join("|"))).size:undefined,taxa:new Set(rows.flatMap(r=>r.roster)).size,records:mode==="panel"?sum(rows.map(r=>r.records)):undefined,score,comparisons:comp,forestRows}
 }
 function pairScore(a,b,roster,type,within){
  let A=weights(a,roster),B=weights(b,roster),x={fa:a.forest,fb:b.forest,a:a.panel,b:b.panel,roster,n:roster.length,vals:{},within};
  let metrics=(w,q)=>{let r={upper:sum(w.map((v,i)=>v*q[i]))};for(let ax of axes[type])r[ax]=F(w,q,roster.map(s=>maps[type].get(s)[ax]));return r}
  let av=metrics(A.w.O,A.q),bv=metrics(B.w.O,B.q);
  for(let m of ["U","H","O"]){let z=metrics(A.w[m],A.q),v=metrics(B.w[m],B.q);x.vals[m]={};for(let k in z){let delta=v[k]-z[k],truth=bv[k]-av[k];x.vals[m][k]={delta,ae:Math.abs(delta-truth),bias:delta-truth,absDelta:Math.abs(delta)}}}
  if(within){
   for(let i=0;i<roster.length;i++)eq(A.w.H[i],B.w.H[i]);
   x.weightTV=tv(A.w.O,B.w.O);x.Htv=tv(A.w.H,B.w.H);eq(x.Htv,0);
   let q=A.q.map((v,i)=>(v+B.q[i])/2);let w0=metrics(A.w.O,q),w1=metrics(B.w.O,q);x.weightOnly={};for(let k in w0){let delta=w1[k]-w0[k],hh=metrics(B.w.H,q)[k]-metrics(A.w.H,q)[k];eq(hh,0);x.weightOnly[k]={delta,absDelta:Math.abs(delta)}}
  }
  return x
 }
 const pairFlat=z=>{let a={};for(let [m,v] of Object.entries(z.vals))for(let [k,x] of Object.entries(v))for(let n of ["ae","bias","absDelta"])a[m+"_"+k+"_"+n]=x[n];return a};
 const withinFlat=z=>({...pairFlat(z),observed_weight_TV:z.weightTV,H_weight_TV:z.Htv,...Object.fromEntries(Object.entries(z.weightOnly).map(([k,v])=>["observed_weight_only_"+k,v.absDelta]))});
 let arms={};for(let type of ["all","AR_PF","digit_PF"]){for(let [id,cut,pseudo,min,omit] of [["primary",5,0,3,[]],["strict",10,0,3,[]],["roster5",5,0,5,[]],["pseudo",5,.5,3,[]],["omit_Madre",5,0,3,["Madre_Selva"]],["omit_Amana",5,0,3,["Amana"]],["count1",1,0,3,[]]]){
  let panels=prepare(cut,pseudo,omit,type),rows=panels.filter(p=>p.rows.size>=min).map(p=>score(p,[...p.rows.keys()].sort(),type)),direct=aggregate(rows,flat);
  let paired=[],within=[];for(let i=0;i<panels.length;i++)for(let j=i+1;j<panels.length;j++){let a=panels[i],b=panels[j],roster=[...a.rows.keys()].filter(s=>b.rows.has(s)).sort();if(roster.length<min)continue;let z=pairScore(a,b,roster,type,a.forest===b.forest);(z.within?within:paired).push(z)}
  let pairs=aggregate(paired,pairFlat,"pair");if(paired.length){pairs.networkDeletes=[...new Set(paired.flatMap(r=>[r.fa,r.fb]))].map(f=>({forest:f,summary:aggregate(paired.filter(r=>r.fa!==f&&r.fb!==f),pairFlat,"pair")})).map(r=>({forest:r.forest,forests:r.summary.forests,forestpairs:r.summary.forestpairs,comparisons:r.summary.comparisons}))}
  let withins=aggregate(within.map(z=>({...z,forest:z.fa})),withinFlat);
  let donorRows=[];for(let p of panels){
   let ds=new Map;for(let s of p.rows.keys()){let other=panels.filter(z=>z.forest!==p.forest&&z.rows.has(s));let f=grp(other,z=>z.forest);if(f.size<2)continue;ds.set(s,mean([...f.values()].map(a=>mean(a.map(z=>Math.log(z.rows.get(s).I))))))}
   let roster=[...ds.keys()].sort();if(roster.length>=min)donorRows.push(score(p,roster,type,ds))
  }
  let donors=aggregate(donorRows,flat);
  arms[type+"_"+id]={direct,pairs,withins,donors,...(id==="primary"?{directRows:rows,pairRows:paired,withinRows:within,donorRows}: {})}
 }}
 return {checks,maxError,arms}
};
console.log(JSON.stringify(run(...paths.map((p,i)=>execFileSync('git',['show',refs[i]+':'+p],{encoding:'utf8',maxBuffer:4194304}))),null,2));
