"use strict";
// Run: node fg7_shared_food_geography.cjs expanded7_species_fold_mse.csv > result.json
function score(csv) {
  const req=(v,m)=>{if(!v)throw Error(m)}, mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
  const lines=csv.trim().split(/\r?\n/),h=lines.shift().split(",");
  const m=["CF","CF_BG","CF_BG_OWN","CF_BG_OPP","CF_BG_SAME","CF_BG_OWN_OPP","CF_BG_OWN_HALF"];
  const data=lines.map(l=>{const v=l.split(",");req(v.length===h.length,"CSV width");const q=Object.fromEntries(h.map((k,i)=>[k,v[i]]));for(const k of m){q[k]=Number(q[k]);req(Number.isFinite(q[k])&&q[k]>=0,"nonnegative finite MSE")}q.genus=q.bat.split(" ")[0];return q;});
  const frames={core:["79","80","82","83","84"],broad:["79","80","82","83","84","85"]};
  const groups={canopy:["artibeus lituratus","artibeus obscurus","chiroderma villosum"],understory:["carollia brevicauda","carollia perspicillata","rhinophylla pumilio","sturnira tildae"]};
  const contrasts={total:["CF_BG_OPP","CF_BG_OWN"],shared:["CF_BG_OPP","CF_BG_SAME"],specific:["CF_BG_SAME","CF_BG_OWN"],shared_vs_background:["CF_BG","CF_BG_SAME"],own_vs_background:["CF_BG","CF_BG_OWN"],same_vs_environment:["CF","CF_BG_SAME"],own_vs_environment:["CF","CF_BG_OWN"],foliage_increment:["CF_BG_OWN","CF_BG_OWN_HALF"]};
  const keys=new Set(data.map(r=>[r.frame,r.guild,r.bat,r.level2].join("|")));
  req(data.length===77&&keys.size===77,"complete unique input");
  let maxClosure=0;
  for(const [f,folds] of Object.entries(frames))for(const [g,bats] of Object.entries(groups))for(const b of bats)for(const k of folds)req(keys.has([f,g,b,k].join("|")),"required row");
  for(const q of data){q.contrasts=Object.fromEntries(Object.entries(contrasts).map(([k,[a,b]])=>[k,q[a]-q[b]]));const c=q.contrasts;maxClosure=Math.max(maxClosure,Math.abs(c.total-c.shared-c.specific),Math.abs(c.own_vs_background-c.shared_vs_background-c.specific))}
  req(maxClosure<1e-12,"rowwise closure");
  const records=[];
  for(const [g,bats] of Object.entries(groups)){
    const genera=[...new Set(bats.map(b=>b.split(" ")[0]))].sort();
    const subsets=[["all",bats],...bats.map(b=>["only_species:"+b,[b]]),...bats.map(b=>["omit_species:"+b,bats.filter(s=>s!==b)]),...genera.map(t=>["only_genus:"+t,bats.filter(s=>s.split(" ")[0]===t)]),...genera.map(t=>["omit_genus:"+t,bats.filter(s=>s.split(" ")[0]!==t)])];
    for(const [name,sp] of subsets) for(const [f,folds] of Object.entries(frames))for(const w of ["species","genus"]){
      const gs=[...new Set(sp.map(s=>s.split(" ")[0]))].sort();
      const agg=(rows,k)=>w==="species"?mean(rows.map(r=>r[k])):mean(gs.map(t=>mean(rows.filter(r=>r.genus===t).map(r=>r[k]))));
      const byfold=Object.fromEntries(folds.map(k=>{const rows=data.filter(q=>q.frame===f&&q.guild===g&&q.level2===k&&sp.includes(q.bat));req(rows.length===sp.length,"subset complete");return [k,Object.fromEntries(m.map(x=>[x,agg(rows,x)]))]}));
      const values=Object.fromEntries(m.map(k=>[k,mean(folds.map(t=>byfold[t][k]))]));
      const out={};for(const [c,[a,b]] of Object.entries(contrasts)){
        const z=folds.map(k=>byfold[k][a]-byfold[k][b]),gain=values[a]-values[b],loo=z.map((_,i)=>mean(z.filter((_,j)=>j!==i)));
        req(Math.abs(gain-mean(z))<1e-12,"aggregate closure");
        const positive=z.filter(v=>v>0).length;
        out[c]={gain,comparator_mse:values[a],target_mse:values[b],relative_gain:values[a]>0?gain/values[a]:null,positive_folds:positive,fold_count:folds.length,fold_gains:Object.fromEntries(folds.map((k,i)=>[k,z[i]])),loo_min:Math.min(...loo),loo_max:Math.max(...loo),frame_pass:gain>0&&positive*3>=2*folds.length&&Math.min(...loo)>0};
      }
      const c=out;req(Math.abs(c.total.gain-c.shared.gain-c.specific.gain)<1e-12,"mean decomposition");
      records.push({guild:g,frame:f,weight:w,subset:name,species:sp,genera:gs,contrasts:out,shared_fraction_of_total:c.total.gain>0&&c.shared.gain>=0&&c.specific.gain>=0?c.shared.gain/c.total.gain:null});
    }
  }
  const both=[];for(const r of records.filter(q=>q.frame==="core")){const b=records.find(q=>q.frame==="broad"&&q.guild===r.guild&&q.weight===r.weight&&q.subset===r.subset);req(b,"paired frames");both.push({guild:r.guild,weight:r.weight,subset:r.subset,passes:Object.fromEntries(Object.keys(contrasts).map(k=>[k,r.contrasts[k].frame_pass&&b.contrasts[k].frame_pass]))})}
  const between=[];for(const w of ["species","genus"])for(const [f,folds] of Object.entries(frames))for(const c of ["total","shared"]){
    const a=records.find(q=>q.frame===f&&q.weight===w&&q.guild==="canopy"&&q.subset==="all").contrasts[c],b=records.find(q=>q.frame===f&&q.weight===w&&q.guild==="understory"&&q.subset==="all").contrasts[c],z=folds.map(k=>a.fold_gains[k]-b.fold_gains[k]),loo=z.map((_,i)=>mean(z.filter((_,j)=>j!==i)));const n=z.filter(v=>v<0).length;between.push({frame:f,weight:w,contrast:c,canopy_minus_understory:mean(z),negative_folds:n,fold_count:z.length,fold_differences:Object.fromEntries(folds.map((k,i)=>[k,z[i]])),loo_min:Math.min(...loo),loo_max:Math.max(...loo),frame_pass:mean(z)<0&&n*3>=2*z.length&&Math.max(...loo)<0})
  }
  const get=(f,g)=>records.find(q=>q.frame===f&&q.guild===g&&q.weight==="species"&&q.subset==="all").contrasts.total.gain;
  req(Math.abs(get("core","understory")-.0107165571)<1e-9&&Math.abs(get("broad","understory")-.0075218261)<1e-9&&Math.abs(get("core","canopy")+.0066489178)<1e-9&&Math.abs(get("broad","canopy")-.0062075476)<1e-9,"FG6 aggregate replay");
  return {stage:"FG7",source_rows:data.length,max_row_closure:maxClosure,source_commit:"39fcbfecceebeb33d5b25d9f12e161ca19775dbb",source_blob:"deb63ea1e3dcd09158f1c1feabd2509d70c510ac",records,both_geographies:both,between_guild:between,limitations:"Post hoc saved-loss arithmetic; genus/roster deletions are reporting subsets, not refits; all resource pools unchanged. Same-vs-opposing and same-vs-own are predictive-error comparisons, not causal shared resource effects or realized substitution. Genus and guild remain confounded."};
}
const fs=require("node:fs"),crypto=require("node:crypto");const raw=fs.readFileSync(process.argv[2]);const sha=crypto.createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");if(sha!=="deb63ea1e3dcd09158f1c1feabd2509d70c510ac")throw Error("source blob mismatch");process.stdout.write(JSON.stringify(score(raw.toString("utf8")),null,2)+"\n");
