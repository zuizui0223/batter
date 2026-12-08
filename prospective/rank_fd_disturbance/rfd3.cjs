const fs=require('node:fs'),crypto=require('node:crypto');
function run(...inputs){
 const csv=s=>{const [h,...r]=s.trim().split(/\r?\n/).map(x=>x.split(","));return r.map((x,i)=>{if(x.length!==h.length)throw Error("width "+i);return Object.fromEntries(h.map((k,i)=>[k,x[i]]))})};
 const [F,train,prior,R,G,I]=inputs.map(csv),mean=x=>x.reduce((s,v)=>s+v,0)/x.length;
 const excl=new Set([...train,...prior].map(x=>x.forest)),r=new Map(R.map(x=>[x.species,x])),g=new Map(G.map(x=>[x.species,x])),positive=x=>x!==undefined&&x!==""&&Number.isFinite(+x)&&+x>0;
 if(F.length!==594||train.length!==337||prior.length!==244)throw Error("source rows");
 const c=F.filter(x=>!excl.has(x.forest)),hist=new Set(["sturnira_lilium","artibeus_jamaicensis","pteronotus_parnelli","pteronotus_parnellii"]);
 const eligible=x=>x.species===x.source_species&&x.tree_match==="True"&&+x.low>=0&&+x.high>=0&&+x.effort_ratio>0;
 const species=[...new Set([...c,...I].map(x=>x.species))].sort();
 function trait(s,mode){let a=r.get(s),b=g.get(s);let R=a&&positive(a["aspect.ratio"])&&positive(a["peak.f"])?[+a["aspect.ratio"],+a["peak.f"]]:null,G=b&&positive(b.AR)&&positive(b.PF)?[+b.AR,+b.PF]:null;return mode==="reported"?R:mode==="global"?G:R||G}
 let seed=120903;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed+.5)/4294967296};const shuf=x=>{let a=x.slice();for(let i=a.length-1;i>0;i--){let j=Math.floor(rand()*(i+1));[a[i],a[j]]=[a[j],a[i]]}return a};
 function perms(a){if(a.length<2)return [a];return a.flatMap((v,i)=>perms(a.filter((_,j)=>j!==i)).map(x=>[v,...x]))}
 function q(x,cap,raw){let l=+x.low,h=+x.high,e=+x.effort_ratio,k=Math.min(l+h,cap)/(l+h);return raw?h/e/(l+h/e):1/(1+Math.exp(-(Math.log((h*k+.5)/(l*k+.5))-Math.log(e))))}
 function weights(X){const m=X[0].map((_,j)=>mean(X.map(x=>x[j]))),D=X.map(x=>mean(x.map((v,j)=>(v-m[j])**2))),v=mean(D);return D.map(x=>(x/v-1)/D.length)}
 const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
 function score(X,Q){const w=weights(X),E=dot(w,Q),n=Q.length;const mu=X[0].map((_,j)=>mean(X.map(x=>x[j]))),v=mean(X.map(x=>mean(x.map((v,j)=>(v-mu[j])**2))));const z=Q.map(q=>1-.5*q),tot=z.reduce((s,v)=>s+v,0),m=X[0].map((_,j)=>X.reduce((s,x,i)=>s+z[i]*x[j],0)/tot),vp=X.reduce((s,x,i)=>s+z[i]*mean(x.map((v,j)=>(v-m[j])**2)),0)/tot;return {E,upper_loss_pct:100*(1-vp/v),retained:tot/n}}
 let out={audit:{input_rows:inputs.map(x=>csv(x).length),exclusions:[...excl].sort(),candidate_forests:[...new Set(c.map(x=>x.forest))].sort(),remaining_count_rows:c.length,trait_conflicts:species.filter(s=>{let a=trait(s,"reported"),b=trait(s,"global");return a&&b&&(a[0]!==b[0]||a[1]!==b[1])}).map(s=>({species:s,reported:trait(s,"reported"),global:trait(s,"global")}))},modes:{}};
 for(const mode of ["reported","global","union"]){
  let all=species.filter(s=>trait(s,mode)),X=all.map(s=>trait(s,mode).map(Math.log)),mu=[0,1].map(j=>mean(X.map(x=>x[j]))),sd=[0,1].map(j=>Math.sqrt(mean(X.map(x=>(x[j]-mu[j])**2))));let T=new Map(all.map((s,i)=>[s,X[i].map((v,j)=>(v-mu[j])/sd[j])]));
  let arms={},intervals={};
  for(const [name,cut,cap,raw,drop] of [["primary",5,30,false,false],["min10",10,30,false,false],["uncapped",5,Infinity,false,false],["raw",5,30,true,false],["historical_excluded",5,30,false,true]]){
   let panels=[];
   for(const [forest,rr] of Object.entries(Object.groupBy(c,x=>x.forest))){
    let records=rr.filter(x=>eligible(x)&&+x.low+ +x.high>=cut&&(!drop||!hist.has(x.species))),matched=records.filter(x=>T.has(x.species)).sort((a,b)=>a.species.localeCompare(b.species));
    let z={forest,method:rr[0].method,eligible:records.length,matched:matched.length,species:matched.map(x=>x.species)};
    if(matched.length<5){z.stop="trait support";panels.push(z);continue}
    const x=matched.map(x=>T.get(x.species)),Q=matched.map(x=>q(x,cap,raw)),w=weights(x),obs=score(x,Q);let exact=Q.length<=9,nu=exact?perms(Q).map(v=>dot(w,v)):Array.from({length:4999},()=>dot(w,shuf(Q)));let ge=nu.filter(v=>v>=obs.E-1e-12).length;
    z={...z,...obs,permutation:{exact,n:nu.length,p:exact?ge/nu.length:(1+ge)/(1+nu.length),null_mean:mean(nu)}};
    if(name==="primary"){let idx=matched.map((x,i)=>i).filter(i=>positive(g.get(matched[i].species)?.analysis_mass_g));if(idx.length>=5){let mm=idx.map(i=>[Math.log(+g.get(matched[i].species).analysis_mass_g)]),qq=idx.map(i=>Q[i]);z.matched_mass={n:idx.length,ARPF:score(idx.map(i=>x[i]),qq),mass:score(mm,qq)}}}
    panels.push(z);
   }
   arms[name]={panels,pooled_gate:Object.fromEntries(["capture","acoustic"].map(m=>[m,{eligible_forests:panels.filter(x=>x.method===m&&!x.stop).length,pass:panels.filter(x=>x.method===m&&!x.stop).length>=3}]))};
  }
  for(const [name,cut,drop] of [["primary",5,false],["min10",10,false],["historical_excluded",5,true]]){
    let a=I.filter(x=>+x.minimum>=cut&&T.has(x.species)&&(!drop||!hist.has(x.species))).sort((a,b)=>a.species.localeCompare(b.species));
    if(a.length<5){intervals[name]={n:a.length,stop:"trait support"};continue}
    let w=weights(a.map(x=>T.get(x.species))),lo=a.map(x=>+x.corrected_q_min),hi=a.map(x=>+x.corrected_q_max);let L=dot(w,w.map((v,i)=>v>=0?lo[i]:hi[i])),U=dot(w,w.map((v,i)=>v>=0?hi[i]:lo[i]));if(L>U+1e-12)throw Error("interval");intervals[name]={n:a.length,species:a.map(x=>x.species),E_outer:[L,U],direction:L>0?"positive":U<0?"negative":"unresolved"};
  }
  out.modes[mode]={trait_roster:all.length,arms,iwokrama:intervals};
 }
 return out;
}
const p=process.argv.slice(2),h=["e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d","c2d9bfa67fca3ce8b3f50b7f8a3e7263c64970bb","2dac5d8d083a439cba08b5c4493032068f87f328","8a3a615e08a42f15df6baf319bd5393d13d801fa","4918c802c8eced5472e6e6bf791ee597abd6973f","b6f35f93b6ad82ad5f143100686b3e79ac38c439"];if(p.length!==6)throw Error('6 source CSVs in protocol order');console.log(JSON.stringify(run(...p.map((x,i)=>{let b=fs.readFileSync(x);if(crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')!==h[i])throw Error('blob');return b.toString('utf8')})),null,2));
