// Node.js: node prospective/integrated_3d_sdm/U2_support.cjs from repo root
const fs=require('fs'),crypto=require('crypto');
const spec={
  "two": [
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
  "jdf": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_INPUT_20261205.json",
    "5de1ad8d9c84116a60469168f30d7e85d203c71d"
  ],
  "geo": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/sdm_forest_inputs.csv",
    "b896c98dd12d178db2e20c13fd8c50f629b41c43"
  ],
  "gps": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/gps_reference_planes/sources.json",
    "a11b2709c7ca500c9574be68ff0c169f5d0dfca9"
  ],
  "ac": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/height_sdm/observations.csv",
    "54708440540f9387f7f4e704e6de72755db9cfac"
  ]
};
const raw={};for(const [k,[path,sha]] of Object.entries(spec)){const b=fs.readFileSync(path);const got=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(got!==sha)throw Error('pin mismatch '+k);raw[k]=b.toString('utf8');}
const b=fs.readFileSync('prospective/integrated_3d_sdm/U2_gedi_site_grid.csv');const got=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(got!=='d902450a2400135b86a0cfcc205a988a2d09b7b5')throw Error('GEDI site grid blob mismatch');raw.gedi=b.toString('utf8');
function analyze(raw){
function parse(s){const [h,...rr]=s.trim().split(/\r?\n/),keys=h.split(",");return rr.map(x=>{let v=x.split(",");if(v.length!==keys.length)throw Error("width");return Object.fromEntries(keys.map((k,i)=>[k,v[i]]))})}
const two=parse(raw.two),south=parse(raw.south),salto=parse(raw.salto),jdf=JSON.parse(raw.jdf),geo=parse(raw.geo),gedi=parse(raw.gedi),ac=parse(raw.ac),gps=JSON.parse(raw.gps).sources;
const H=Object.fromEntries(jdf.sites.map(s=>[s.forest,s.canopy])),g=Object.fromEntries(geo.map(s=>[s.forest,s])),d=Object.fromEntries(gedi.map(s=>[s.forest,s]));let joined=[];
for(const s of gedi){const t=g[s.forest];if(!t||Math.abs(+s.lat-+t.lat)>1e-10||Math.abs(+s.lon-+t.lon)>1e-10)throw Error("geo key");const j=jdf.sites.find(x=>x.forest===s.forest);if(j&&Math.max(Math.abs(j.canopy-+t.canopy),Math.abs(j.profile-+s.profile),Math.abs(j.alternative-+s.alternative),Math.abs(j.neighborhood-+s.neighborhood))>1e-10)throw Error("context mismatch");joined.push({forest:s.forest,lat:+s.lat,lon:+s.lon,coarse_row:+t.row,coarse_col:+t.column,gedi_row:+s.row,gedi_col:+s.col,gedi_complete:s.containing_complete==="True",canopy_proxy_m:+t.canopy,jdf_match:!!j,profile:s.profile===""?null:+s.profile})}
const normalize=s=>s.trim().toLowerCase().replace(/\s+/g,"_");
const shape={Amana:[[0,3],[17,35]],Madre_Selva:[[.5,2.5],[12,20]],Mocoa:[[0,3],[10,20]],Paranapiacaba:[[0,3],[4,7],[8,12]],SaltoMorato:[[0,3],[4,8],[8,null]],BDFFP:[[0,2.5],[17,30]]};
let panels=[];
function add(f,sp,source,c,eff,origin){if(c.some(v=>!Number.isInteger(v)||v<0))throw Error("count");if(normalize(sp)!==normalize(source))return;panels.push({forest:f,species:sp,counts:c,effort:eff,origin,canopy:H[f],n:c.reduce((a,b)=>a+b,0)});}
for(const r of two.filter(r=>r.method==="capture"&&["Amana","Madre_Selva","Mocoa","BDFFP"].includes(r.forest))){if(+r.low + +r.high!==+r.records)throw Error("margin");add(r.forest,r.species,r.source_species,[+r.low,+r.high],[1,+r.effort_ratio],"two_layer");}
for(const r of south.filter(r=>r.forest==="Paranapiacaba"))add(r.forest,r.species,r.species,[+r.low,+r.middle,+r.high],[1,1,1],"three_layer");
for(const r of salto)add("SaltoMorato",r.species,r.species,[+r.low,+r.middle,+r.high],[1,1,1],"three_layer");
let uniq=new Set(panels.map(x=>x.forest+"|"+x.species));if(uniq.size!==panels.length)throw Error("duplicate");
const trait=new Set(jdf.traits.map(r=>r.species));
const corr=(a,b)=>{let ma=a.reduce((s,x)=>s+x,0)/a.length,mb=b.reduce((s,x)=>s+x,0)/b.length;let aa=a.map(x=>x-ma),bb=b.map(x=>x-mb);return aa.reduce((s,x,i)=>s+x*bb[i],0)/Math.sqrt(aa.reduce((s,x)=>s+x*x,0)*bb.reduce((s,x)=>s+x*x,0))};
const jacc=(a,b)=>Math.max(0,Math.min(a[1],b[1])-Math.max(a[0],b[0]))/(Math.max(a[1],b[1])-Math.min(a[0],b[0]));
const original=["Amana","Madre_Selva","Mocoa","Paranapiacaba","SaltoMorato"],scenarios=[{id:"five_all_literal",sites:original,traitOnly:false},{id:"six_add_Bernard_diagnostic",sites:[...original,"BDFFP"],traitOnly:false},{id:"five_JDF_trait_roster",sites:original,traitOnly:true}];
let results=[];
for(const sc of scenarios)for(const cut of [1,5,10]){
let rr=panels.filter(r=>sc.sites.includes(r.forest)&&r.n>=cut&&(!sc.traitOnly||trait.has(r.species)));
let by={};for(let r of rr)(by[r.species]??=[]).push(r);
const repeat=Object.entries(by).filter(([s,v])=>v.length>=2).map(([s,v])=>({species:s,forests:v.map(r=>r.forest),n:v.reduce((s,r)=>s+r.n,0),canopy_span:Math.max(...v.map(r=>r.canopy))-Math.min(...v.map(r=>r.canopy))})).sort((a,b)=>b.canopy_span-a.canopy_span||a.species.localeCompare(b.species));
const fs=sc.sites.map(f=>({forest:f,canopy:H[f],strata:shape[f].length,panels:rr.filter(r=>r.forest===f).length,captures:rr.filter(r=>r.forest===f).reduce((s,r)=>s+r.n,0)}));
const pairs=[];
for(let i=0;i<fs.length;i++)for(let j=i+1;j<fs.length;j++){let a=fs[i],b=fs[j];let common=Object.keys(by).filter(s=>by[s].some(r=>r.forest===a.forest)&&by[s].some(r=>r.forest===b.forest)).sort();
let ga=shape[a.forest],gb=shape[b.forest],same=ga.length===gb.length,closed=same&&[...ga,...gb].every(x=>x[1]!==null);
let sim=closed?Math.min(...ga.map((g,k)=>jacc(g,gb[k]))):null;
pairs.push({a:a.forest,b:b.forest,canopy_difference:Math.abs(a.canopy-b.canopy),common_taxa:common.length,taxa:common,same_layer_count:same,closed_intervals:closed,min_interval_jaccard:sim});
}
let screen={};for(const threshold of [.5,.7,.9])for(const delta of [3,5]){const pass=pairs.filter(p=>p.common_taxa>0&&p.min_interval_jaccard!==null&&p.min_interval_jaccard>=threshold&&p.canopy_difference>=delta);screen[threshold+"_"+delta]={pairs:pass.length,taxa:new Set(pass.flatMap(p=>p.taxa)).size}}
results.push({scenario:sc.id,cut,panels:rr.length,taxa:Object.keys(by).length,captures:rr.reduce((s,r)=>s+r.n,0),forests:fs,repeat_taxa:repeat.length,repeat_taxa_span_gt5:repeat.filter(r=>r.canopy_span>5).length,repeated:repeat,forest_canopy_vs_three_strata_r:corr(fs.map(f=>f.canopy),fs.map(f=>f.strata===3?1:0)),pairs,screen});
}
const overlaps=[];
for(const forest of ["Amana","BDFFP"])for(const min of [1,5,10]){
const C=two.filter(r=>r.forest===forest&&r.method==="capture"&&+r.records>=min&&normalize(r.source_species)===normalize(r.species)),A=two.filter(r=>r.forest===forest&&r.method==="acoustic"&&+r.records>=min&&normalize(r.source_species)===normalize(r.species));
const Cset=new Set(C.map(r=>r.species)),Aset=new Set(A.map(r=>r.species)),match=[...Cset].filter(x=>Aset.has(x)).sort();
const pooled=match.map(s=>{const c=C.find(r=>r.species===s),a=A.find(r=>r.species===s);return {species:s,capture_low:+c.low,capture_high:+c.high,acoustic_low:+a.low,acoustic_high:+a.high}});
let hm={};for(const r of ac.filter(r=>r.forest===forest))hm[r.species]=(hm[r.species]||0)+ +r.count;
overlaps.push({forest,min,capture_taxa:Cset.size,pooled_acoustic_taxa:Aset.size,common_taxa:match.length,common:pooled,multiheight_acoustic_taxa:Object.values(hm).filter(x=>x>=min).length,common_multiheight:[...Cset].filter(s=>(hm[s]||0)>=min).sort(),same_exact_sampling_unit_verified:0,calibrated_detection_kernel_verified:0});
}
const gpsTaxa=new Set(gps.map(r=>normalize(r.taxon)));return {context_join:{matched_sites:joined.length,complete_gedi_sites:joined.filter(r=>r.gedi_complete).length,exact_JDF_site_context_matches:joined.filter(r=>r.jdf_match).length,rows:joined},geometry:shape,scenarios:results,method_overlap:overlaps,gps_taxon_overlap:{unique_gps_taxa:gpsTaxa.size,with_candidate_capture:[...gpsTaxa].filter(s=>panels.some(p=>p.species===s)).sort(),verified_same_sampling_unit:0},status:"SUPPORT_STOP_NO_NEW_FIT",notes:["Nominal geometry and raster canopy proxy, not local field calibration. Salto upper open: no cap imposed.","Bernard geometry from B3 protocol; used only as diagnostic; overlap with Silva unresolved and Silva not stacked.","Unrestricted literal taxa are not confirmed modern taxon concepts; >=5 is descriptive not preregistered.","Jaccard diagnostic thresholds chosen in this analysis; not biological gates or likelihood tests.","No inference of independent paired capture-acoustic sample, detection or abundance; no pooled fit."]};
}
console.log(JSON.stringify(analyze(raw),null,2));
