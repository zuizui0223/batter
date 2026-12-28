// Aggregate predeclared matched-stratum loss curves; never opens original tracking coordinates.
function summarize(receipts){
  const need=(x,m)=>{if(!x)throw Error(m)},mean=x=>x.reduce((a,b)=>a+b,0)/x.length;
  const grid=Array.from({length:401},(_,i)=>(i-200)/100);
  need(receipts.length===9&&new Set(receipts.map(r=>r.panel)).size===9,"nine panels");
  const panels=receipts.map(r=>({panel:r.panel,taxon:r.taxon,marine:r.marine,status:r.status,pairs:r.native_pairs,individuals:r.native_individuals,time_quantiles:r.interval_quantiles_s,terrain_quantiles:r.terrain_change_quantiles_m,strata:r.strata.map(s=>({time_bin:s.time_bin,terrain_bin:s.terrain_bin,pairs:s.pairs,individuals:s.individuals,supported:s.supported,beta:s.beta,weight_mass:s.weight_mass}))}));
  const admitted=receipts.filter(r=>r.status==="EVALUATED"&&!r.marine);
  const taxa=[...new Set(admitted.map(r=>r.taxon))].sort();
  const keys=Array.from({length:12},(_,i)=>Math.floor(i/3)+":"+i%3);
  const lookup={};
  for(const k of keys){
    const [t,g]=k.split(":").map(Number);lookup[k]={};
    for(const taxon of taxa){
      const rows=admitted.filter(r=>r.taxon===taxon).flatMap(r=>r.strata.filter(s=>s.supported&&s.time_bin===t&&s.terrain_bin===g).map(s=>({...s,panel:r.panel})));
      if(rows.length){
        need(rows.every(s=>s.huber.length===401&&s.mae.length===401&&s.huber.every(Number.isFinite)&&s.mae.every(Number.isFinite)),"finite curve");
        lookup[k][taxon]={h:grid.map((_,i)=>mean(rows.map(s=>s.huber[i]))),m:grid.map((_,i)=>mean(rows.map(s=>s.mae[i]))),panels:rows.map(s=>s.panel)};
      }
    }
  }
  const common=keys.filter(k=>Object.keys(lookup[k]).length>=4);
  const included=taxa.filter(s=>common.some(k=>lookup[k][s]));
  const byTime=[...new Set(common.map(k=>k[0]))],byTerrain=[...new Set(common.map(k=>k[2]))];
  const rectangle=byTime.some((t,i)=>byTime.slice(i+1).some(u=>byTerrain.some((g,j)=>byTerrain.slice(j+1).some(h=>[t+":"+g,t+":"+h,u+":"+g,u+":"+h].every(k=>common.includes(k))))));
  const coverage=panels.map(r=>{const rows=r.strata.filter(s=>s.supported&&common.includes(s.time_bin+":"+s.terrain_bin));return {panel:r.panel,taxon:r.taxon,marine:r.marine,pairs:rows.reduce((a,b)=>a+b.pairs,0),native_pairs:r.pairs,fraction:r.pairs?rows.reduce((a,b)=>a+b.pairs,0)/r.pairs:null,weight_mass:rows.reduce((a,b)=>a+b.weight_mass,0)}});
  const taxonCoverage=included.map(s=>{let rows=coverage.filter(p=>p.taxon===s);return {taxon:s,pair_fraction:rows.reduce((a,b)=>a+b.pairs,0)/rows.reduce((a,b)=>a+b.native_pairs,0),panel_equal_fraction:mean(rows.map(p=>p.fraction)),panel_equal_weight_mass:mean(rows.map(p=>p.weight_mass))}});
  const ps=receipts.filter(r=>r.taxon==="Phyllostomus hastatus");
  const Pcommon=ps.length===3&&ps.every(p=>p.status==="EVALUATED")?keys.filter(k=>ps.every(p=>p.strata.some(s=>s.supported&&s.time_bin+":"+s.terrain_bin===k))):[];
  const matchedP=Pcommon.map(k=>({stratum:k,panels:ps.map(p=>{let s=p.strata.find(s=>s.time_bin+":"+s.terrain_bin===k);return {panel:p.panel,pairs:s.pairs,individuals:s.individuals,beta:s.beta}})}));
  const out={status:"SUPPORT_STOP",common_strata:common,strata_taxa:keys.map(k=>({stratum:k,taxa:Object.keys(lookup[k]),n:Object.keys(lookup[k]).length})),included_taxa:included,rectangle,coverage,taxon_coverage:taxonCoverage,matched_P_hastatus:matchedP,panels};
  if(common.length<2||included.length<4)return out;
  const models=["Z0","G1","constant",...(byTime.length>=2?["time"]:[]),...(byTerrain.length>=2?["terrain"]:[]),...(rectangle?["joint"]:[])];
  function argmin(h){return grid.map((_,i)=>i).sort((i,j)=>h[i]-h[j]||Math.abs(grid[i])-Math.abs(grid[j])||grid[i]-grid[j])[0]}
  const scores=[];
  for(const s of included){
    const train={};
    for(const k of common){
      const r=Object.entries(lookup[k]).filter(([t])=>t!==s).map(([_,x])=>x);
      need(r.length>=3,"train taxa");
      train[k]=grid.map((_,i)=>mean(r.map(x=>x.h[i])));
    }
    const pooled=ks=>argmin(grid.map((_,i)=>mean(ks.map(k=>train[k][i]))));
    const constant=pooled(common);
    const held=common.filter(k=>lookup[k][s]);
    const rows=held.map(k=>{
      const idx={Z0:200,G1:300,constant};
      if(models.includes("time"))idx.time=pooled(common.filter(x=>x[0]===k[0]));
      if(models.includes("terrain"))idx.terrain=pooled(common.filter(x=>x[2]===k[2]));
      if(models.includes("joint"))idx.joint=pooled([k]);
      return {stratum:k,panels:lookup[k][s].panels,beta:Object.fromEntries(models.map(m=>[m,grid[idx[m]]])),MAE:Object.fromEntries(models.map(m=>[m,lookup[k][s].m[idx[m]]]))}
    });
    scores.push({taxon:s,strata:rows,MAE:Object.fromEntries(models.map(m=>[m,mean(rows.map(r=>r.MAE[m]))]))});
  }
  const comparisons={};
  for(const m of models.filter(m=>["time","terrain","joint"].includes(m))){
    const gain=scores.map(s=>s.MAE.constant-s.MAE[m]),zero=scores.map(s=>s.MAE.Z0-s.MAE[m]);
    const omit=gain.map((_,i)=>mean(gain.filter((_,j)=>i!==j))),omit0=zero.map((_,i)=>mean(zero.filter((_,j)=>i!==j)));
    comparisons[m]={gain_constant:mean(gain),gain_Z0:mean(zero),positive_both:scores.filter(s=>s.MAE[m]<Math.min(s.MAE.constant,s.MAE.Z0)).length,omit_constant:[Math.min(...omit),Math.max(...omit)],omit_Z0:[Math.min(...omit0),Math.max(...omit0)]};
    comparisons[m].exploratory_candidate=comparisons[m].positive_both>=Math.ceil(.8*scores.length)&&Math.min(...omit)>0&&Math.min(...omit0)>0;
  }
  out.status="EVALUATED_EXPLORATORY_ONLY";out.models=models;out.scores=scores;out.equal_taxon_MAE=Object.fromEntries(models.map(m=>[m,mean(scores.map(s=>s.MAE[m]))]));out.comparisons=comparisons;
  out.coverage_limit=taxonCoverage.some(s=>s.pair_fraction<.5);
  return out;
}
if(typeof module!=="undefined")module.exports={summarize};
if(typeof require!=="undefined"&&require.main===module){const fs=require("fs");let r=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));fs.writeFileSync(process.argv[3],JSON.stringify(summarize(r.receipts),null,2)+"\n")}
