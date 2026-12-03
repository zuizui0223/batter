// Rebuild B3_INPUT_SUBSET.json and phylogeny.npz from original pinned git sources.
const {execFileSync}=require("node:child_process"),{writeFileSync}=require("node:fs");
function parse(s){let a=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===','){r.push(v);v=""}else if(c==='\n'){r.push(v.replace(/\r$/,""));a.push(r);r=[];v=""}else v+=c}if(q)throw Error("unclosed quote");if(r.length||v){r.push(v.replace(/\r$/,""));a.push(r)}let h=a.shift();return a.filter(r=>r.length>1||r[0]!=="").map(r=>{if(r.length!==h.length)throw Error("csv width");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
function subset(d,source_commit,source_git_blobs){
 const w=new Map(parse(d.wing).map(r=>[r.id,r]));const valid=x=>x!==""&&Number.isInteger(+x)&&+x>=0;const complete=s=>w.has(s)&&["AR","WL_N_m2","mass_g_physical"].every(k=>w.get(s)[k]!==""&&Number.isFinite(+w.get(s)[k])&&+w.get(s)[k]>0);
 const r=parse(d.records).filter(r=>["Bernard","Ingle"].includes(r.study)&&r.above_canopy==="False"&&r.method==="net"&&r.unit==="captures"&&valid(r.lower)&&valid(r.upper)&&+r.lower+ +r.upper>=5&&complete(r.species));
 const m=parse(d.field).filter(r=>r.forest==="Mocoa"&&r.method==="capture"&&r.tree_match==="True"&&valid(r.low)&&valid(r.high)&&+r.low+ +r.high>=5&&complete(r.species));
 const cand="artibeus_lituratus carollia_perspicillata chiroderma_villosum desmodus_rotundus glossophaga_soricina micronycteris_megalotis molossus_molossus myotis_albescens phyllostomus_discolor phyllostomus_hastatus saccopteryx_bilineata trachops_cirrhosus uroderma_bilobatum vampyrodes_caraccioli".split(" ");
 const obs=[...r.map(x=>[x.study,x.species,+x.lower,+x.upper]),...m.map(x=>["Mocoa",x.species,+x.low,+x.high])];if(new Set(obs.map(x=>x[0]+"|"+x[1])).size!==obs.length)throw Error("duplicate");
 const taxa=[...new Set([...cand,...obs.map(x=>x[1])])].sort(),traits=taxa.map(s=>{const x=w.get(s);if(!complete(s))throw Error("trait incomplete");return [s,+x.AR,+x.WL_N_m2,+x.mass_g_physical,x.foraging_stratum]});if(obs.length!==15||traits.length!==22)throw Error("census");
 return{source_commit,obs,traits,source_git_blobs};
}
const ref="33d12d9e6f2ca8b5082a66dbca14a04d84a336f9",files={
  "records": {
    "path": "prospective/macro_community_fd/wing_call_transfer/multicontinent_observed_strata/records.csv",
    "blob": "8c8aa538c031709a78e00c2018c11d683bb769c8"
  },
  "wing": {
    "path": "prospective/macro_community_fd/wing_call_transfer/outputs/macro_foraging_wings/species.csv",
    "blob": "5799ff9d0e37a71eeccc932526c839be2c890889"
  },
  "tree": {
    "path": "prospective/macro_community_fd/wing_call_transfer/multicontinent_observed_strata/phylogeny.npz",
    "blob": "6cee48bb5039b2c5bb917fabe321d33367773b2a"
  },
  "field": {
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv",
    "blob": "e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
  }
};
const data={};for(const [k,f] of Object.entries(files)){const loc=ref+":"+f.path;const h=execFileSync("git",["rev-parse",loc],{encoding:"utf8"}).trim();if(h!==f.blob)throw Error(k+" blob");const bytes=execFileSync("git",["show",loc],{maxBuffer:1e7});if(k==="tree")writeFileSync("phylogeny.npz",bytes);else data[k]=bytes.toString("utf8");}writeFileSync("input_subset.json",JSON.stringify(subset(data,ref,Object.fromEntries(Object.entries(files).map(([k,v])=>[k,v.blob]))))+"\n");
