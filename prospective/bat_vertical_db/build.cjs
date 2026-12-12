// Build internal long-format JSONL from pinned archive files and staged table extracts.
// Run from repository root: node prospective/bat_vertical_db/build.cjs [output-directory]
const fs=require('node:fs');const path=require('node:path');const crypto=require('node:crypto');
function parse(s){
 const rows=[];let r=[],v="",q=false;
 for(let i=0;i<s.length;i++){const c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===","){r.push(v);v=""}else if(c==="\n"){r.push(v.replace(/\r$/,""));if(r.some(x=>x!==""))rows.push(r);r=[];v=""}else v+=c}
 if(q)throw Error("unclosed quote");if(r.length||v){r.push(v.replace(/\r$/,""));rows.push(r)}
 const h=rows.shift();return rows.map((x,i)=>{if(x.length!==h.length)throw Error(`CSV width ${i} ${x.length} ${h.length}`);return Object.fromEntries(h.map((k,j)=>[k,x[j]]))})
}
function build(archive,ledger,intake,meta){
 const A=parse(archive),L=parse(ledger),I=parse(intake),M=parse(meta);let checks=0;
 function check(c,msg){checks++;if(!c)throw Error(msg)}
 function n(x){return x===""||x==null?null:Number(x)}
 const key=(f,m,c)=>[f,m,c].join("|");
 const led=new Map(L.map(x=>[key(x.forest,x.method,x.condition),x]));check(led.size===L.length,"ledger key uniqueness");
 check(A.length===594&&L.length===27,"pinned archive row counts");
 const oldCat=A.filter(x=>x.forest==="Catuaba"&&x.method==="capture");
 check(oldCat.length===23&&oldCat.reduce((s,x)=>s+Number(x.records),0)===73,"old Catuaba total");
 const newCat=I.filter(x=>x.forest==="Catuaba");
 for(const x of oldCat){const r=newCat.find(z=>z.archive_taxon_key===x.species);check(r&&n(r.lower_count)===n(x.low)&&n(r.upper_count)===n(x.high),"Catuaba cell mismatch "+x.species)}
 const pairs=new Set(),out=[];
 for(const x of A){if(x.forest==="Catuaba"&&x.method==="capture")continue;const l=led.get(key(x.forest,x.method,x.condition));check(!!l,"unmatched ledger "+x.forest);const k=key(x.forest,x.method,x.condition)+"|"+x.species;check(!pairs.has(k),"duplicate "+k);pairs.add(k);
 for(const [layer,count] of [["lower",x.low],["upper",x.high]]){const c=n(count);check(c===null||(Number.isFinite(c)&&c>=0),"archive count");out.push({pair_id:k,campaign_id:l.candidate_campaign_id,landscape_id:l.landscape_group,forest:x.forest,condition:x.condition,method:x.method,layer,taxon_original:x.source_species,taxon_key:x.species,taxon_resolution:"archive_label_not_taxonomically_reaudited",count:c,recaptures:null,count_status:c===null?"missing":c===0?"archive_zero_unverified":"archive_record",effort_m2h:null,effort_upper_lower_ratio:n(x.effort_ratio),native_height_note:l.sampled_strata,height_min_m:null,height_max_m:null,effort_note:l.effort_original,unit_note:l.unit_effort_basis,source_url:l.source_url,source_locator:x.source,role:l.eligible_primary==="true"?"development_reaudit_required":"development_excluded_prior",rights:l.source_rights})}}
 for(const x of I){const k=key(x.forest,"capture","pooled")+"|"+(x.archive_taxon_key||x.taxon_original);check(!pairs.has(k),"duplicate intake "+k);pairs.add(k);
 for(const [layer,count,recap] of [["lower",x.lower_count,x.lower_recaptures],["upper",x.upper_count,x.upper_recaptures]]){const m=M.find(z=>z.campaign===x.campaign&&z.layer===layer);check(!!m,"missing intake metadata");const c=n(count),r=n(recap);check(Number.isInteger(c)&&c>=0&&(r===null||Number.isInteger(r)&&r>=0&&r<=c),"intake count");out.push({pair_id:k,campaign_id:x.campaign,landscape_id:m.landscape,forest:x.forest,condition:"pooled",method:"capture",layer,taxon_original:x.taxon_original,taxon_key:x.archive_taxon_key||null,taxon_resolution:x.taxon_resolution,count:c,recaptures:r,count_status:c===0?(x.forest==="Catuaba"?"printed_dash_zero_supported_by_margins":"printed_zero"):"printed_count",effort_m2h:n(m.effort_m2h),effort_upper_lower_ratio:x.forest==="MorroSaoPedro"?1:null,native_height_note:m.height_note,height_min_m:n(m.height_min_m),height_max_m:n(m.height_max_m),effort_note:m.effort_note,unit_note:"captures; recaptures separate when reported",source_url:m.source_url,source_locator:x.locator,role:m.status,rights:m.license})}}
 check(out.length===1210&&pairs.size===605,"assembled shape");check(new Set(out.map(x=>x.pair_id+"|"+x.layer)).size===out.length,"cell key uniqueness");
 const stat=(rows)=>({cells:rows.length,pairs:new Set(rows.map(x=>x.pair_id)).size,landscapes:new Set(rows.map(x=>x.landscape_id)).size,taxon_keys:new Set(rows.map(x=>x.taxon_key).filter(Boolean)).size,unresolved_cells:rows.filter(x=>x.taxon_key===null).length,missing_count_cells:rows.filter(x=>x.count===null).length,record_sum:rows.reduce((s,x)=>s+(x.count??0),0)});
 const group=(f)=>Object.fromEntries([...new Set(out.map(f))].map(k=>[k,stat(out.filter(x=>f(x)===k))]));
 const pc=out.filter(x=>x.forest==="MorroSaoPedro"),cc=out.filter(x=>x.forest==="Catuaba");
 const sum=(xs,l)=>xs.filter(x=>x.layer===l).reduce((s,x)=>s+x.count,0);
 check(sum(pc,"lower")===87&&sum(pc,"upper")===20&&pc.reduce((s,x)=>s+x.recaptures,0)===29,"Pires margins");
 check(sum(cc,"lower")===143&&sum(cc,"upper")===54,"Catuaba margins");
 check(cc.filter(x=>x.layer==="lower"&&x.count>0).length===21&&cc.filter(x=>x.layer==="upper"&&x.count>0).length===15,"Catuaba richness");
 const oldKeys=new Set(A.filter(x=>x.method==="capture").map(x=>x.species));
 const known=I.filter(x=>x.forest==="MorroSaoPedro"&&oldKeys.has(x.archive_taxon_key));
 const unique=new Set(out.map(x=>x.taxon_key).filter(Boolean));
 const receipt={status:"INTERNAL_DATABASE_BUILD_VERIFIED; NO_INDEPENDENT_HOLDOUT_FIT",archive_rows:A.length,archive_label_count:new Set(A.map(x=>x.species)).size,archive_landscapes:new Set(A.map(x=>x.forest)).size,assembled_cells:out.length,assembled_pairs:pairs.size,landscapes:new Set(out.map(x=>x.landscape_id)).size,archive_style_nonempty_taxon_keys:unique.size,unresolved_original_labels:[...new Set(out.filter(x=>!x.taxon_key).map(x=>x.taxon_original))],missing_count_cells:out.filter(x=>x.count===null).length,by_method:group(x=>x.method),by_role:group(x=>x.role),pires:{...stat(pc),lower:87,upper:20,recaptures:29,previous_capture_label_matches:known.length},catuaba:{...stat(cc),lower:143,upper:54,previous_archive_captures:73,additional_captures:124,old_exact_rows_cellwise_verified:oldCat.length},checks,limitations:["archive observations copied in memory only, generated database local; original rights not reverified","taxon keys are archive matching identifiers, not a new accepted-name validation","Morro Sao Pedro absent in pinned ledger, not proven absent all branch histories; outcomes already viewed; development only","Catuaba full table replaces rather than adds to old partial rows; effort conflict unresolved","no primary-fit designation inferred from historical flags; all sources require current admission audit","numeric observations verified against extracted text and margins; web PDF screenshot failed, independent visual transcription pending"]};
 return {out,receipt}
}
const read=(p)=>fs.readFileSync(p,'utf8');const verify=(p,expected)=>{const b=fs.readFileSync(p);const sha=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(sha!==expected)throw Error('Pinned input mismatch '+p+' '+sha);};
verify("prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d");verify("manuscripts/forest_structure_resources/FIELD_SOURCE_LEDGER_v1.0.2.csv","5464efb57a4ea15a6caf24d505cae6fd044f2a1c");
const res=build(read("prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv"),read("manuscripts/forest_structure_resources/FIELD_SOURCE_LEDGER_v1.0.2.csv"),read(path.join(__dirname,'intake_counts.csv')),read(path.join(__dirname,'intake_layers.csv')));const out=process.argv[2]||'/tmp/bat_vertical_db';fs.mkdirSync(out,{recursive:true});fs.writeFileSync(path.join(out,'observations.jsonl'),res.out.map(x=>JSON.stringify(x)).join('\n')+'\n');fs.writeFileSync(path.join(out,'build_receipt.json'),JSON.stringify(res.receipt,null,2)+'\n');process.stdout.write(JSON.stringify(res.receipt,null,2)+'\n');
