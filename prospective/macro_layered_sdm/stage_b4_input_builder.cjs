// Node 18+, run from repo with pinned source commit present.
const {execFileSync}=require('node:child_process');
function csv(s){let a=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===','){r.push(v);v=""}else if(c==='\n'){r.push(v.replace(/\r$/,""));a.push(r);r=[];v=""}else v+=c}if(q)throw Error("unclosed quote");if(r.length||v){r.push(v.replace(/\r$/,""));a.push(r)}let h=a.shift();return a.filter(r=>r.length>1||r[0]!=="").map(r=>{if(r.length!==h.length)throw Error("csv width");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
function build(data){
 let field=csv(data.field),wing=csv(data.wing);let w=new Map(wing.map(r=>[r.id,r]));if(w.size!==wing.length)throw Error("duplicate wing");
 const name=s=>/^[a-z]+_[a-z]+$/.test(s),integer=s=>s!==""&&Number.isInteger(+s)&&+s>=0,complete=s=>w.has(s)&&["AR","WL_N_m2","mass_g_physical"].every(k=>w.get(s)[k]!==""&&Number.isFinite(+w.get(s)[k])&&+w.get(s)[k]>0);
 const a=field.filter(r=>r.method==="capture"&&!["BDFFP","Makiling","Mocoa","PedrasGrandes"].includes(r.forest));
 const b=a.filter(r=>name(r.species)&&integer(r.low)&&integer(r.high)&&+r.low+ +r.high>=5);
 if(b.some(r=>+r.records!==+r.low+ +r.high))throw Error("count total");
 if(new Set(b.map(r=>[r.forest,r.condition,r.species].join("|"))).size!==b.length)throw Error("duplicate");
 const c=b.filter(r=>r.tree_match==="True"),d=c.filter(r=>complete(r.species));
 const rows=d.map(r=>[r.forest,r.condition,r.species,+r.low,+r.high,r.source]);
 const sp=[...new Set(d.map(r=>r.species))].sort(),traits=sp.map(s=>{let r=w.get(s);return[s,+r.AR,+r.WL_N_m2,+r.mass_g_physical]});
 return {census:{external_capture_rows:a.length,exact_count5:b.length,archived_tree_match:c.length,complete_wing:d.length,forests:[...new Set(a.map(r=>r.forest))].sort()},rows,traits}
}
const ref="33d12d9e6f2ca8b5082a66dbca14a04d84a336f9",files={"field":{"path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","blob":"e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"},"wing":{"path":"prospective/macro_community_fd/wing_call_transfer/outputs/macro_foraging_wings/species.csv","blob":"5799ff9d0e37a71eeccc932526c839be2c890889"}};
const data={};for(const [k,f] of Object.entries(files)){const loc=ref+':'+f.path;if(execFileSync('git',['rev-parse',loc],{encoding:'utf8'}).trim()!==f.blob)throw Error('blob');data[k]=execFileSync('git',['show',loc],{encoding:'utf8',maxBuffer:1e7})};process.stdout.write(JSON.stringify(build(data))+'\n');
