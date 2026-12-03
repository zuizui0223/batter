// Reproduce stage-A support-only census from pinned git blobs (Node.js, no deps).
const {execFileSync}=require('node:child_process');
function parse(s){
 let rows=[],row=[],v="",quoted=false;
 for(let i=0;i<s.length;i++){let c=s[i];if(quoted){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else quoted=false}else v+=c;}else if(c==='"'){quoted=true}else if(c===','){row.push(v);v=""}else if(c==='\n'){row.push(v.replace(/\r$/,""));rows.push(row);row=[];v=""}else v+=c}
 if(quoted)throw Error("unclosed quote");if(row.length||v){row.push(v.replace(/\r$/,""));rows.push(row)}
 let head=rows.shift();return rows.filter(r=>r.length>1||r[0]!=="").map(r=>{if(r.length!==head.length)throw Error("bad CSV width");return Object.fromEntries(head.map((k,i)=>[k,r[i]]))});
}
function audit(data){
 const d=Object.fromEntries(Object.entries(data).map(([k,v])=>[k,parse(v)]));
 const unique=(rows,f)=>new Set(rows.map(f)).size, count=(rows,sp="species",forest="forest")=>({rows:rows.length,taxa:unique(rows,r=>r[sp]),genera:unique(rows,r=>r[sp].split("_")[0]),forests:unique(rows,r=>r[forest])}), pos=x=>x!==""&&Number.isFinite(+x)&&+x>0, integer=x=>x!==""&&Number.isInteger(+x)&&+x>=0, name=x=>/^[a-z]+_[a-z]+$/.test(x);
 const lookup=(rows,key)=>{const m=new Map();for(const r of rows){if(m.has(r[key]))throw Error("duplicate "+key+" "+r[key]);m.set(r[key],r)}return m};
 const wing=lookup(d.wings,"id"),traits=lookup(d.traits,"species"),site=lookup(d.sites,"forest"),eff=lookup(d.effort,"study"),maps=lookup(d.maps,"species");
 const complete=t=>t&&["AR","WL_N_m2","mass_g_physical"].every(k=>pos(t[k]));const wingok=s=>complete(wing.get(s));const guild=s=>wingok(s)&&["A","Ar","G","S"].includes(wing.get(s).foraging_stratum);
 if(unique(d.field,r=>[r.forest,r.method,r.condition,r.species].join("|"))!==d.field.length)throw Error("duplicate field key");
 if(unique(d.records,r=>[r.continent,r.method,r.landscape,r.study,r.context,r.species].join("|"))!==d.records.length)throw Error("duplicate multicontinent key");
 let field=d.field.filter(r=>name(r.species)&&integer(r.low)&&integer(r.high)&&+r.low+ +r.high>=5);
 if(field.some(r=>+r.records!==+r.low+ +r.high))throw Error("count mismatch");
 const tree=field.filter(r=>r.tree_match==="True"), capture=tree.filter(r=>r.method==="capture"), acoustic=tree.filter(r=>r.method==="acoustic"), geo=capture.filter(r=>site.has(r.forest)), geoWing=geo.filter(r=>wingok(r.species)), geoGuild=geoWing.filter(r=>guild(r.species)), geoMap=geoGuild.filter(r=>maps.has(r.species));
 const geoRaw=geo.filter(r=>r.source_species.toLowerCase().replace(/ /g,"_")===r.species);
 let rec=d.records.filter(r=>name(r.species)&&r.above_canopy==="False"&&integer(r.lower)&&integer(r.upper)&&+r.lower+ +r.upper>=5), recEff=rec.filter(r=>r.method==="net"&&r.unit==="captures"&&eff.has(r.study)), recWing=recEff.filter(r=>wingok(r.species)), recGuild=recWing.filter(r=>guild(r.species));
 const per=Array.from(site.keys()).sort().map(f=>{const a=geo.filter(r=>r.forest===f),b=geoGuild.filter(r=>r.forest===f);return{forest:f,rows:a.length,taxa:unique(a,r=>r.species),complete_wing_guild_taxa:unique(b,r=>r.species),complete_wing_guild_rows:b.length,exact_raw_label_rows:geoRaw.filter(r=>r.forest===f).length,canopy_provenance:"96-km gridded woody pixel mean (not site measurement)",primary_admitted:false}});
 const perEff=Array.from(eff.keys()).sort().map(s=>{const a=recEff.filter(r=>r.study===s),b=recGuild.filter(r=>r.study===s);return{study:s,landscape:a[0]?.landscape??null,taxa:unique(a,r=>r.species),wing_guild_taxa:unique(b,r=>r.species),upper_placement:eff.get(s).upper_placement,canopy_independent_site_measurement_verified:false,primary_admitted:false}});
 const foragingConflicts=d.traits.filter(t=>complete(t)&&wingok(t.species)).map(t=>({species:t.species,delta:Math.max(...["AR","WL_N_m2","mass_g_physical"].map(k=>Math.abs(+t[k]- +wing.get(t.species)[k])))})).filter(r=>r.delta>1e-8);
 return {status:"PARTIAL_INPUT_CENSUS_STOP_BEFORE_FIT",candidate_data:{wings:{rows:d.wings.length,taxa:wing.size,complete_physical:d.wings.filter(complete).length,complete_wing_guild:d.wings.filter(r=>guild(r.id)).length},multicontinent:{all:count(d.records,"species","landscape"),studies:unique(d.records,r=>r.study),eligible_integer_within_canopy:count(rec,"species","landscape"),effort_known_net:count(recEff,"species","landscape"),effort_wing:count(recWing,"species","landscape"),effort_wing_guild:count(recGuild,"species","landscape")},all_pair:{total_rows:d.field.length,eligible:count(field),tree_matched:count(tree),capture:count(capture),acoustic:count(acoustic),geo_13_capture:count(geo),geo_13_raw_exact:count(geoRaw),geo_13_wing:count(geoWing),geo_13_wing_guild:count(geoGuild),geo_13_wing_guild_old_map_roster:count(geoMap),map_roster:maps.size}},per_forest:per,per_effort_study:perEff,source_trait_conflicts:foragingConflicts,admitted_primary:{forests:0,studies:0,taxa:0,genera:0,interpretation:"No candidate forest certified all frozen local height, independently measured canopy, effort and PAVD co-location criteria from these source tables. This is an admission stop, not proof no source can be acquired."},model_scores_computed:false,limits:["13 forest table canopy is a coarse pixel mean, not a verified field canopy measurement","4 effort-known forests canopy from meta-table potentially imputed; placement intervals cross or lack frozen half-canopy boundary; exact local pairing missing","field_inventory effort_ratio includes assumed unity and mixed original sources; not verified observation effort for every row","tree_match column is archived match flag, not independent verification of binary tree/covariance","V94/V83 ZIPs not present in current runtime; V95B artifact metadata verified but not raw bytes/re-extraction","old map roster overlap is not MDD/V94 crosswalk","exact taxon IDs refer to archived crosswalk; source labels retained; no additional synonym mapping","no B0-B4 scores, no new ecological test"]};
}
const ref="33d12d9e6f2ca8b5082a66dbca14a04d84a336f9", sources={
  "records": {
    "path": "prospective/macro_community_fd/wing_call_transfer/multicontinent_observed_strata/records.csv",
    "git_blob": "8c8aa538c031709a78e00c2018c11d683bb769c8"
  },
  "traits": {
    "path": "prospective/macro_community_fd/wing_call_transfer/multicontinent_observed_strata/traits.csv",
    "git_blob": "949148fdccbfb9627eb9739eb4a716155b010b98"
  },
  "effort": {
    "path": "prospective/macro_community_fd/wing_call_transfer/multicontinent_observed_strata/forest_effort.csv",
    "git_blob": "73697fdbe0eaafc15cbdc2eae611c7fbb9bb848e"
  },
  "wings": {
    "path": "prospective/macro_community_fd/wing_call_transfer/outputs/macro_foraging_wings/species.csv",
    "git_blob": "5799ff9d0e37a71eeccc932526c839be2c890889"
  },
  "field": {
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv",
    "git_blob": "e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
  },
  "sites": {
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/sdm_forest_inputs.csv",
    "git_blob": "b896c98dd12d178db2e20c13fd8c50f629b41c43"
  },
  "maps": {
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/sdm_map_support.csv",
    "git_blob": "4cfd79f29dcd10669194e18ce94e991a4e05d2fd"
  }
};
const data={};for(const [key,s] of Object.entries(sources)){const blob=execFileSync('git',['rev-parse',ref+':'+s.path],{encoding:'utf8'}).trim();if(blob!==s.git_blob)throw Error(key+' hash mismatch');data[key]=execFileSync('git',['show',ref+':'+s.path],{encoding:'utf8',maxBuffer:10e6});}
console.log(JSON.stringify(audit(data),null,2));
