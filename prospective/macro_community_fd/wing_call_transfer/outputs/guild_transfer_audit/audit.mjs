// D04: exact frozen prediction audit. Usage: node audit.mjs predictions.csv scores.csv v55b_predictions.csv
import fs from 'node:fs';
import crypto from 'node:crypto';
const paths=process.argv.slice(2);if(paths.length!==3)throw Error('three input paths required');
const inputs=paths.map(p=>fs.readFileSync(p));
const blobs=["d735fa87081e306696021634a812e0233be3212f","2b40e9b8efc982ed49f31d571ee94117a364498a","91707b2970e11d443580c00006be43b004580f7f"];
for(let i=0;i<3;i++){const b=inputs[i];const h=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(h!==blobs[i])throw Error('source blob mismatch');}
function audit(pred,score,env){
 const check=(x,m)=>{if(!x)throw Error(m)};
 const parse=s=>{let [h,...lines]=s.trimEnd().split(/\r?\n/);let keys=h.split(",");return lines.map((l,i)=>{let a=l.split(",");check(a.length===keys.length,"csv row "+i);return Object.fromEntries(keys.map((k,j)=>[k,a[j]]))})};
 const group=(a,f)=>{let m=new Map;for(const x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 const mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
 const uniq=a=>new Set(a).size;
 const fam=new Map;
 const valid=new Set;
 for(const r of parse(env).filter(x=>x.design==="primary24"&&x.cohort==="full")){
  if(fam.has(r.species))check(fam.get(r.species)===r.family,"family inconsistency");
  fam.set(r.species,r.family);valid.add(JSON.stringify([r.region,r.genus,r.species]));
 }
 const archived=parse(score);
 const raw=parse(pred).filter(x=>Number(x.penalty)===1&&["B","wing"].includes(x.model));
 const pairs=[];
 for(const a of group(raw,r=>JSON.stringify([r.roster,r.region,r.genus,r.species,r.label])).values()){
  check(a.length===2&&uniq(a.map(x=>x.model))===2,"pair");
  const b=a.find(x=>x.model==="B"),w=a.find(x=>x.model==="wing");
  check(valid.has(JSON.stringify([b.region,b.genus,b.species]))&&fam.has(b.species),"missing mapping");
  check(["open","narrow"].includes(b.label),"label");
  for(const x of a){let p=+x.p_open;check(p>0&&p<1,"probability");check(Math.abs(+x.loss+(x.label==="open"?Math.log(p):Math.log1p(-p)))<1e-8,"loss replay")}
  pairs.push({roster:b.roster,region:b.region,genus:b.genus,species:b.species,label:b.label,family:fam.get(b.species),B:+b.loss,W:+w.loss,pB:+b.p_open,pW:+w.p_open});
 }
 const logadd=(a,b)=>a===-Infinity?b:b===-Infinity?a:Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
 function cond(z,y){
  let k=y.reduce((s,x)=>s+x,0), dp=Array(k+1).fill(-Infinity);dp[0]=0;
  for(const v of z)for(let j=k;j>=1;j--)dp[j]=logadd(dp[j],dp[j-1]+v);
  return (dp[k]-z.reduce((s,v,i)=>s+v*y[i],0))/z.length;
 }
 function brute(z,y){const k=y.reduce((s,x)=>s+x,0);let q=-Infinity;function rec(i,j,s){if(j===0){q=logadd(q,s);return}if(z.length-i<j)return;rec(i+1,j-1,s+z[i]);rec(i+1,j,s)}rec(0,k,0);return(q-z.reduce((s,v,i)=>s+v*y[i],0))/z.length}
 function aggregate(a){const regs=group(a,r=>r.region);let sums={B:0,W:0};let weighted=[];for(const [region,rs] of regs){const gs=group(rs,r=>r.genus);for(const g of gs.values())for(const r of g){let weight=1/regs.size/gs.size/g.length;weighted.push({...r,weight});for(const m of ["B","W"])sums[m]+=weight*r[m]}}
 return {...sums,gain:sums.B-sums.W,regions:regs.size,weighted}}
 function cagg(a){if(!a.length)return null;let regs=group(a,x=>x.region),B=mean([...regs.values()].map(g=>mean(g.map(x=>x.B)))),W=mean([...regs.values()].map(g=>mean(g.map(x=>x.W)))),U=mean([...regs.values()].map(g=>mean(g.map(x=>x.uniform))));return {regions:regs.size,strata:a.length,B,W,uniform:U,gain:B-W,wing_vs_uniform:U-W,region_scores:[...regs].map(([region,g])=>({region,strata:g.length,B:mean(g.map(x=>x.B)),W:mean(g.map(x=>x.W)),gain:mean(g.map(x=>x.B-x.W))}))}}
 let result={scope:"Retrospective fixed-prediction diagnostic; not independent ecological validation",rosters:{}};
 for(const [roster,rs] of group(pairs,r=>r.roster)){
  const all=aggregate(rs);
  for(const [m,k] of [["B","B"],["wing","W"]]){
   let a=archived.find(x=>x.roster===roster&&+x.penalty===1&&x.selection==="all"&&x.model===m);
   check(a&&Math.abs(+a.loss-all[k])<1e-10,"archived score replay");
  }
  const strata=[],mixedKeys=new Set;
  for(const [key,g] of group(rs,r=>JSON.stringify([r.region,r.family]))){
   const y=g.map(r=>+(r.label==="open")),k=y.reduce((s,v)=>s+v,0),n=g.length,mixed=k>0&&k<n;
   let s={region:g[0].region,family:g[0].family,n,k,genera:uniq(g.map(r=>r.genus)),opposite_pairs:k*(n-k),species:g.map(r=>r.species),mixed};
   if(mixed){
    mixedKeys.add(key);
    for(const [p,m] of [["pB","B"],["pW","W"]]){
     const z=g.map(r=>Math.log(r[p])-Math.log1p(-r[p]));
     s[m]=cond(z,y);check(Math.abs(s[m]-cond(z.map(v=>v+7),y))<1e-10,"shift");
     if(n<=20)check(Math.abs(s[m]-brute(z,y))<1e-10,"brute");
    }
    s.uniform=cond(Array(n).fill(0),y);s.gain=s.B-s.W;
   }
   strata.push(s);
  }
  const mixed=strata.filter(x=>x.mixed);
  const contribution={pure:{rows:0,weight:0,B:0,W:0,gain:0},mixed:{rows:0,weight:0,B:0,W:0,gain:0}};
  for(const r of all.weighted){const t=contribution[mixedKeys.has(JSON.stringify([r.region,r.family]))?"mixed":"pure"];t.rows++;t.weight+=r.weight;t.B+=r.weight*r.B;t.W+=r.weight*r.W;t.gain+=r.weight*(r.B-r.W)}
  const deletion=[...new Set(mixed.map(s=>s.family))].map(f=>({excluded_family:f,conditional:cagg(mixed.filter(s=>s.family!==f))}));
  result.rosters[roster]={unique_species:uniq(rs.map(x=>x.species)),rows:rs.length,families:uniq(rs.map(x=>x.family)),overall:{B:all.B,W:all.W,gain:all.gain,regions:all.regions},contribution,conditional:cagg(mixed),mixed_support:{strata:mixed.length,families:uniq(mixed.map(x=>x.family)),regions:uniq(mixed.map(x=>x.region)),rows:mixed.reduce((s,x)=>s+x.n,0),unique_species:uniq(mixed.flatMap(x=>x.species)),pairs:mixed.reduce((s,x)=>s+x.opposite_pairs,0)},deletion,strata};
 }
 return result;
}
console.log(JSON.stringify(audit(...inputs.map(b=>b.toString('utf8'))),null,2));
