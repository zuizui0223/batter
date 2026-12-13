// G24 matched-roster accounting. Inputs pinned to original archive; not independent evidence or causal model.
const {execFileSync}=require('child_process');
const refs=["2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645","2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645","d2c5cd72950225e32e5fd27b936d37399b3d9524"],paths=["prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/traits.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json"];
const run=function run(field,traits,jdf){
 const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,group=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 let checks=0,maxError=0;function eq(a,b,tol=1e-9){let e=Math.abs(a-b);checks++;maxError=Math.max(maxError,e);if(!(e<tol))throw Error("check "+a+" "+b)}
 function csv(s){let [h,...ls]=s.trim().split(/\r?\n/).map(l=>l.split(","));return ls.map(l=>{if(l.length!==h.length)throw Error("csv");return Object.fromEntries(h.map((k,i)=>[k,l[i]]))})}
 let raw=csv(field).map(r=>{for(let k of ["records","low","high","effort_ratio"])r[k]=r[k]===""?NaN:+r[k];r.panel=r.forest+"|"+r.condition;return r});eq(raw.length,594);
 const t=csv(traits).filter(r=>r.flag==="False"&&+r.AR>0&&+r.PF>0), logs=t.map(r=>[Math.log(+r.AR),Math.log(+r.PF)]),mu=[0,1].map(i=>mean(logs.map(x=>x[i]))),sd=[0,1].map(i=>Math.sqrt(mean(logs.map(x=>(x[i]-mu[i])**2))));
 const standard=new Map(t.map((r,i)=>[r.species,{AR:[(logs[i][0]-mu[0])/sd[0]],PF:[(logs[i][1]-mu[1])/sd[1]]}]));
 const dt=new Map(Object.entries(JSON.parse(jdf).full.scaled).map(([s,v])=>{if(v.length!==5||!v.every(Number.isFinite))throw Error("digit shape");return [s,{digit:[v[3],v[4]],PF:[v[1]]}]}));
 const maps={AR_PF:standard,digit_PF:dt};const capOmit=["Amana","Catuaba","Pinkaiti","Paracou"],acOmit=["Aargau","Apennines","BDFFP","Bavarian","Belarus_E1","Greensboro","Thayatal"];
 const axes={AR_PF:["AR","PF"],digit_PF:["digit","PF"]};
 function F(w,q,x){
   let m=sum(w.map((v,i)=>v*q[i])),dim=x[0].length;
   eq(sum(w),1);if(!q.every(v=>v>=0&&v<=1))throw Error("q range");
   let center=Array.from({length:dim},(_,j)=>sum(w.map((v,i)=>v*x[i][j])));
   let V=sum(w.map((v,i)=>v*sum(x[i].map((z,j)=>(z-center[j])**2))));
   if(m<1e-14||m>1-1e-14||V<1e-14)return {f:0,deg:true};
   let cv=Array.from({length:dim},(_,j)=>sum(w.map((v,i)=>v*(q[i]-m)*(x[i][j]-center[j]))));
   let f=sum(cv.map(v=>v*v))/(m*(1-m)*V);
   // Independent between-layer mean identity and direct pairwise total variance.
   let hi=Array.from({length:dim},(_,j)=>sum(w.map((v,i)=>v*q[i]*x[i][j]))/m),lo=Array.from({length:dim},(_,j)=>sum(w.map((v,i)=>v*(1-q[i])*x[i][j]))/(1-m));
   let V2=0;for(let i=0;i<w.length;i++)for(let j=0;j<i;j++)V2+=w[i]*w[j]*sum(x[i].map((z,k)=>(z-x[j][k])**2));
   eq(V,V2);eq(f,m*(1-m)*sum(hi.map((v,j)=>(v-lo[j])**2))/V);
   if(!(f>=-1e-10&&f<=1+1e-9))throw Error("F bound "+f);
   return {f,deg:false}
 }
 function rate(r,transform){let e=transform==="unadjusted"?1:r.effort_ratio,h=r.high/e,l=r.low,w=h+l,q=h/w;
   if(transform==="pseudo"){h=(r.high+.5)/e;l=r.low+.5;w=h+l;q=h/w}
   if(transform==="cap_q"){let n=Math.min(30,r.records);h=(n*r.high/r.records+.5)/e;l=n*r.low/r.records+.5;q=h/(h+l)}
   return {w,q}
 }
 function prepare(method,type,cut,omit){
   const T=maps[type],rows=raw.filter(r=>r.method===method&&r.tree_match==="True"&&r.forest!=="PedrasGrandes"&&!omit.includes(r.forest)&&r.records>=cut&&T.has(r.species)&&r.effort_ratio>0&&Number.isFinite(r.effort_ratio)&&Number.isInteger(r.low)&&Number.isInteger(r.high)&&r.low>=0&&r.high>=0&&r.high+r.low===r.records);
   let panels=[...group(rows,r=>r.panel)].map(([id,a])=>{if(new Set(a.map(r=>r.species)).size!==a.length)throw Error("dup");if(new Set(a.map(r=>r.effort_ratio)).size!==1)throw Error("effort");return {id,forest:a[0].forest,rows:new Map(a.map(r=>[r.species,r]))}}).sort((a,b)=>a.id.localeCompare(b.id));
   return panels
 }
 function calc(panels,type,minShared,transform,omitF=null,omitT=null){
   let T=maps[type],rows=[];for(let i=0;i<panels.length;i++)for(let j=i+1;j<panels.length;j++){
     let a=panels[i],b=panels[j];if(a.forest===b.forest||a.forest===omitF||b.forest===omitF)continue;
     let taxa=[...a.rows.keys()].filter(s=>s!==omitT&&b.rows.has(s)).sort();if(taxa.length<minShared)continue;
     let A=taxa.map(s=>rate(a.rows.get(s),transform)),B=taxa.map(s=>rate(b.rows.get(s),transform));
     let wa=A.map(r=>r.w/sum(A.map(v=>v.w))),wb=B.map(r=>r.w/sum(B.map(v=>v.w))),qa=A.map(r=>r.q),qb=B.map(r=>r.q),u=taxa.map(()=>1/taxa.length);
     let ma=sum(wa.map((v,i)=>v*qa[i])),mb=sum(wb.map((v,i)=>v*qb[i])),mab=sum(wa.map((v,i)=>v*qb[i])),mba=sum(wb.map((v,i)=>v*qa[i]));
     let mp=.5*((mba-ma)+(mb-mab)),mq=.5*((mab-ma)+(mb-mba));eq(mb-ma,mp+mq);
     let metrics={m:{delta:mb-ma,p:mp,q:mq,eqdelta:sum(u.map((v,i)=>v*(qb[i]-qa[i]))),deg:0,Fa:ma,Fb:mb}};
     for(let ax of axes[type]){
       let x=taxa.map(s=>T.get(s)[ax]);let aa=F(wa,qa,x),ab=F(wa,qb,x),ba=F(wb,qa,x),bb=F(wb,qb,x),eu=F(u,qa,x),ev=F(u,qb,x);
       let p=.5*((ba.f-aa.f)+(bb.f-ab.f)),q=.5*((ab.f-aa.f)+(bb.f-ba.f));eq(bb.f-aa.f,p+q);
       metrics[ax]={delta:bb.f-aa.f,p,q,eqdelta:ev.f-eu.f,deg:[aa,ab,ba,bb].filter(z=>z.deg).length,Fa:aa.f,Fb:bb.f};
     }
     rows.push({a:a.id,b:b.id,fa:a.forest,fb:b.forest,forestpair:[a.forest,b.forest].sort().join("|"),taxa,metrics})
   }
   if(!rows.length)return {forestpairs:0,panels:0,forests:0,taxa:0};
   const metricKeys=["m",...axes[type]],fields=["absDelta","absP","absQ","diff","absEqualDelta","opposite","degenerate","zeroDelta"];
   function measure(r,ax){let z=r.metrics[ax],p=Math.abs(z.p),q=Math.abs(z.q);return {absDelta:Math.abs(z.delta),absP:p,absQ:q,diff:q-p,absEqualDelta:Math.abs(z.eqdelta),opposite:+(z.p*z.q< -1e-14),degenerate:+(z.deg>0),zeroDelta:+(Math.abs(z.delta)<1e-12)}}
   function agg(x){return Object.fromEntries(fields.map(k=>[k,mean(x.map(v=>v[k]))]))}
   function add(v){return {...v,qShare:v.absP+v.absQ>0?v.absQ/(v.absP+v.absQ):null}}
   const pairs=[...group(rows,r=>r.forestpair)].map(([k,v])=>({pair:k,fa:v[0].fa,fb:v[0].fb,metrics:Object.fromEntries(metricKeys.map(ax=>[ax,agg(v.map(r=>measure(r,ax)))]))}));
   let fset=[...new Set(rows.flatMap(r=>[r.fa,r.fb]))].sort();let fr=fset.map(f=>({forest:f,n:pairs.filter(r=>r.fa===f||r.fb===f).length,metrics:Object.fromEntries(metricKeys.map(ax=>[ax,add(agg(pairs.filter(r=>r.fa===f||r.fb===f).map(r=>r.metrics[ax])))]))}));
   let summary={};for(let ax of metricKeys){let z=add(agg(fr.map(r=>r.metrics[ax])));eq(z.diff,z.absQ-z.absP);summary[ax]={...z,qWins:fr.filter(r=>r.metrics[ax].diff>1e-12).length,pWins:fr.filter(r=>r.metrics[ax].diff< -1e-12).length,rawPanel:add(agg(rows.map(r=>measure(r,ax)))),equalPair:add(agg(pairs.map(r=>r.metrics[ax])))}}
   return {forestpairs:pairs.length,panels:rows.length,forests:fset.length,taxa:new Set(rows.flatMap(r=>r.taxa)).size,mean_roster:mean(rows.map(r=>r.taxa.length)),summary,fr,rows}
 }
 let arms={};
 for(let method of ["capture","acoustic"])for(let type of Object.keys(maps)){
  for(let [name,cut,min,trans,omit] of [["primary",5,3,"raw",[]],["strict",10,3,"raw",[]],["roster5",5,5,"raw",[]],["pseudo",5,3,"pseudo",[]],["cap_q",5,3,"cap_q",[]],["unadjusted",5,3,"unadjusted",[]],["source_omit",5,3,"raw",method==="capture"?capOmit:acOmit]]){
   let panels=prepare(method,type,cut,omit),v=calc(panels,type,min,trans);let id=method+"_"+type+"_"+name;
   if(!v.forests){arms[id]={...v,eligible_panels:panels.length};continue}
   let f=[...new Set(v.rows.flatMap(r=>[r.fa,r.fb]))],s=[...new Set(v.rows.flatMap(r=>r.taxa))];
   let small=z=>({forests:z.forests,forestpairs:z.forestpairs,panels:z.panels,taxa:z.taxa,summary:z.summary?Object.fromEntries(Object.entries(z.summary).map(([k,m])=>[k,{diff:m.diff,qShare:m.qShare}])):undefined});
   let fd=f.map(forest=>({forest,...small(calc(panels,type,min,trans,forest,null))})),td=s.map(taxon=>({taxon,...small(calc(panels,type,min,trans,null,taxon))}));
   let {rows,fr,...rest}=v;
   for(let ax of Object.keys(rest.summary)){
     let d1=fd.filter(z=>z.forests>0).map(z=>z.summary[ax].diff),d2=td.filter(z=>z.forests>0).map(z=>z.summary[ax].diff);
     rest.summary[ax].forest_delete_range=d1.length?[Math.min(...d1),Math.max(...d1)]:null;rest.summary[ax].taxon_delete_range=d2.length?[Math.min(...d2),Math.max(...d2)]:null;
     rest.summary[ax].forest_delete_estimable=d1.length;rest.summary[ax].taxon_delete_estimable=d2.length;
   }
   arms[id]={...rest,eligible_panels:panels.length,support:v.forests>=5&&v.taxa>=10&&v.forestpairs>=10,forestRows:fr,forest_deletions:fd,taxon_deletions:td,rows:name==="primary"?rows:undefined}
  }
 }
 return {checks,maxError,trait_support:{AR_PF:standard.size,digit_PF:dt.size},arms}
};
console.log(JSON.stringify(run(...paths.map((p,i)=>execFileSync('git',['show',refs[i]+':'+p],{encoding:'utf8',maxBuffer:4194304}))),null,2));
