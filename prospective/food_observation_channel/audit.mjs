// Independent audit; node audit.mjs <repository root> <results dir>
import fs from 'node:fs';
import path from 'node:path';
function independent(input,outputs){
  // Independent CSV parser: records consist of comma-delimited fields, with quoted
  // fields permitted to contain newlines and doubled double quotes.
  function read(s){
    const records=[];let cells=[],i=0;
    while(i<s.length){
      let v="";
      if(s[i]==='"'){i++;while(i<s.length){if(s[i]==='"'){i++;if(s[i]==='"'){v+='"';i++;continue}break}v+=s[i++]}}
      else{let j=i;while(i<s.length&&!/[,\r\n]/.test(s[i]))i++;v=s.slice(j,i)}
      cells.push(v);
      if(s[i]===","){i++;if(i===s.length)cells.push("");else continue}
      else{if(s[i]==="\r")i++;if(s[i]==="\n")i++}
      if(cells.length>1||cells[0]!=="")records.push(cells);
      cells=[]
    }
    const h=records.shift();return records.map(r=>{if(r.length!==h.length)throw Error("record width "+r.length+" "+h.length);return Object.fromEntries(h.map((k,j)=>[k,r[j]]))})
  }
  const s=read(input.source),l=read(input.links),p=read(input.pairs),o={};for(const [k,v] of Object.entries(outputs))o[k]=k==="result"?JSON.parse(v):read(v);
  const checks={counts:0,membership:0,traits:0,retention:0,matched:0,identity:0,external:0},maxError={};const equal=(k,x,y,label)=>{if(typeof y==="number"){if(!Number.isFinite(Number(x)))throw Error(k+" nonnum "+label);const e=Math.abs(Number(x)-y);maxError[k]=Math.max(maxError[k]||0,e);if(e>1e-10)throw Error(k+" "+label+" "+x+" != "+y)}else if(String(x??"")!==String(y??""))throw Error(k+" "+label+" "+x+" != "+y);checks[k]++};
  const U=a=>Array.from(new Set(a)),key=(...x)=>x.join("\x1f"),linkKey=x=>key(x.group,x.area,x.bat,x.accepted_id),siteKey=x=>key(x.group,x.area,x.reference_component,x.SiteCode);
  const classify=m=>m.trim()==="Feces collection"?"F":m.includes("Feces collection")?"M":m.trim()==="Experimental"?"E":"N";
  const uniqOn=(a,f)=>[...new Map(a.map(x=>[f(x),x])).values()];
  const fields={fruit_width:"fruit_width_mm_excluding_documented_photographs",seed_width:"seed_width_mm_excluding_documented_photographs",vegetative_max_height:"plant_max_vegetative_height_m"};
  const finite=(x,f)=>x[f]!==""&&x[f]!=="NA"&&Number.isFinite(+x[f])&&+x[f]>0;
  const geom=(a,f)=>{let v=a.filter(x=>finite(x,f)).map(x=>Math.log(+x[f]));return v.length?Math.exp(v.reduce((a,b)=>a+b,0)/v.length):null};
  const membership=new Map();for(const x of s){const k=linkKey(x);if(!membership.has(k))membership.set(k,[]);membership.get(k).push(x)}
  equal("counts",o.links.length,296,"link rows");equal("counts",s.length,386,"source rows");equal("counts",membership.size,l.length,"source dedup links");
  for(const r of o.links){
    const rs=membership.get(linkKey(r));if(!rs)throw Error("missing membership");const cs=U(rs.map(x=>classify(x.sampling_method))).sort();
    equal("membership",r.channels.split("|").sort().join("|"),cs.join("|"),r.accepted_id);equal("membership",r.has_F,String(cs.includes("F")),r.accepted_id);equal("membership",r.has_FM,String(cs.includes("F")||cs.includes("M")),r.accepted_id);equal("membership",r.n_source_rows,rs.length,r.accepted_id);
    const orig=l.find(x=>linkKey(x)===linkKey(r));if(!orig)throw Error("absent source link");
    for(const [a,f] of Object.entries(fields))equal("traits",r[a],finite(orig,f)?+orig[f]:null,r.accepted_id+" "+a);
  }
  for(const c of o.channel){
    const a=s.filter(x=>c.scope==="all"||(c.scope==="literal"?x.sampling_method===c.channel:classify(x.sampling_method)===c.channel));
    const b=uniqOn(a,linkKey);
    const counts={source_rows:a.length,regional_links:b.length,plants:U(a.map(x=>x.accepted_id)).length,bats:U(a.map(x=>x.bat)).length,bat_area_units:U(a.map(x=>key(x.group,x.area,x.bat))).length,references:U(a.map(x=>x.reference_component)).length,sites:U(a.map(siteKey)).length,areas:U(a.map(x=>x.area)).length,groups:U(a.map(x=>x.group)).length};
    for(const [k,v] of Object.entries(counts))equal("counts",c[k],v,c.channel+" "+k);
    for(const [axis,f] of Object.entries(fields)){
      const r=o.trait.find(x=>x.scope===c.scope&&x.channel===c.channel&&x.axis===axis);if(!r)throw Error("trait table missing");
      const pp=uniqOn(a,x=>x.accepted_id);
      for(const [prefix,rs] of [["source",a],["link",b],["plant",pp]]){
        let n=rs.filter(x=>finite(x,f)).length;equal("traits",r[prefix+"_total"],rs.length,axis);equal("traits",r[prefix+"_known"],n,axis);equal("traits",r[prefix+"_coverage"],rs.length?n/rs.length:null,axis);
        if(prefix!=="source"){equal("traits",r[prefix+"_geomean"],geom(rs,f),axis);const vals=rs.filter(x=>finite(x,f)).map(x=>+x[f]);equal("traits",r[prefix+"_min"],vals.length?Math.min(...vals):null,axis);equal("traits",r[prefix+"_max"],vals.length?Math.max(...vals):null,axis)}
      }
    }
  }
  function members(x){return U(membership.get(linkKey(x)).map(z=>classify(z.sampling_method)))}
  for(const r of [...o.retention,...o.units]){
    const rs=l.filter(x=>(!r.group||x.group===r.group)&&(!r.area||x.area===r.area)&&(!r.bat||x.bat===r.bat));
    const f=rs.filter(x=>members(x).includes("F")),fm=rs.filter(x=>members(x).some(c=>c==="F"||c==="M"));
    for(const [k,v] of Object.entries({link_total:rs.length,F_links:f.length,FM_links:fm.length,F_link_retention:f.length/rs.length,FM_link_retention:fm.length/rs.length,plant_total:U(rs.map(x=>x.accepted_id)).length,F_plants:U(f.map(x=>x.accepted_id)).length,FM_plants:U(fm.map(x=>x.accepted_id)).length}))equal("retention",r[k],v,r.scope+" "+k);
    for(const [axis,field] of Object.entries(fields)){
      const a=rs.filter(x=>finite(x,field)),b=f.filter(x=>finite(x,field)),c=fm.filter(x=>finite(x,field));
      for(const [k,v] of Object.entries({known_links:a.length,F_known_links:b.length,FM_known_links:c.length,F_retention:a.length?b.length/a.length:null,FM_retention:a.length?c.length/a.length:null}))equal("retention",r[axis+"_"+k],v,axis+" "+k)
    }
  }
  for(const r of o.matched){
    const rs=l.filter(x=>x.group===r.group&&x.area===r.area&&x.bat===r.bat),f=rs.filter(x=>members(x).includes("F")),n=rs.filter(x=>members(x).includes("N")),field=fields[r.axis],fk=f.filter(x=>finite(x,field)),nk=n.filter(x=>finite(x,field)),ok=fk.length>=3&&nk.length>=3&&fk.length/f.length>=.5&&nk.length/n.length>=.5;
    equal("matched",r.F_plants,f.length,r.bat);equal("matched",r.N_plants,n.length,r.bat);equal("matched",r.shared_plants,f.filter(x=>members(x).includes("N")).length,r.bat);equal("matched",r.F_known,fk.length,r.bat);equal("matched",r.N_known,nk.length,r.bat);equal("matched",r.eligible,String(ok),r.bat);
    equal("matched",r.N_minus_F_mean_log,ok?Math.log(geom(n,field)/geom(f,field)):null,r.bat);
  }
  const pm=new Map(p.map(x=>[key(x.pair_id,x.rank),x]));for(const r of o.pairOut){const b=pm.get(key(r.pair_id,r.rank));if(!b)throw Error("pair missing");const a=s.filter(x=>x.group===b.group&&x.area===b.area&&x.reference_component===b.reference&&x.SiteCode===b.site);const methods=U(a.map(x=>x.sampling_method));if(methods.length!==1)throw Error("site method");equal("identity",r.channel,classify(methods[0]),r.pair_id);for(const k of ["T","A","d","original_weight"])equal("identity",r[k],+b[k],r.pair_id)}
  for(const r of o.identity){
    const rr=o.pairOut.filter(x=>x.rank===r.rank&&x.channel===r.channel);
    const w=rr.reduce((a,x)=>a+(+x.original_weight),0);equal("identity",r.pair_rows,rr.length,r.rank+r.channel);equal("identity",r.original_weight,w,r.rank+r.channel);
    for(const k of ["T","A","d"]){let v=rr.reduce((a,x)=>a+(+x.original_weight)*(+x[k]),0);equal("identity",r[k+"_contribution"],v,r.rank+r.channel);equal("identity",r["mean_"+k],w?v/w:null,r.rank+r.channel)}
  }
  for(const method of ["DNA metabarcoding","seed morphology"]){const a=o.external.filter(x=>x.method===method),r=o.result.external_context.aggregates.find(x=>x.method===method);for(const k of ["selected","identified","not_identified","named_species","taxon_labels","records"])equal("external",r[k],a.reduce((v,x)=>v+(+x[k]),0),method+" "+k)}
  return {status:"PASS",checks,total:Object.values(checks).reduce((a,b)=>a+b,0),maxError,output_rows:Object.fromEntries(Object.entries(o).filter(([k])=>k!=="result").map(([k,v])=>[k,v.length])),limitations:["Independent implementation against the same frozen inputs, not an independent ecological dataset or inference test.","External arithmetic checked; no individual-sample reconstruction."]};
}
const [root,out]=process.argv.slice(2);if(!root||!out)throw Error('repository root and output dir required');const input={};for(const [name,ref,p,sha] of [["source","2cd93460b961fa4f33ca03c9c1f12674b9d726e8","prospective/macro_layered_sdm/B64A_SOURCE_EVIDENCE_WITH_TRAITS.csv","fd87b8d5a037413bc0a0c8cfd24bbe3544cd067a"],["links","2cd93460b961fa4f33ca03c9c1f12674b9d726e8","prospective/macro_layered_sdm/B64A_OBSERVED_RESOURCE_TRAITS.csv","2a294a4229c721bba5b50fe0718d57f111834686"],["pairs","ce999018974dec575bcbc65b7aef335adc6a4f7b","prospective/resource_identity_resolution/pair_metrics.csv","3155f72b9a9733f97098b84e8aeafc7c51109add"]])input[name]=fs.readFileSync(path.join(root,p),'utf8');const names={"result":"result.json","channel":"source_channel_summary.csv","trait":"trait_channel_summary.csv","links":"regional_link_channels.csv","retention":"regional_retention.csv","units":"bat_area_retention.csv","matched":"matched_unit_support.csv","matchedSummary":"matched_summary.csv","identity":"identity_by_channel.csv","pairOut":"pair_channel_metrics.csv","external":"external_comparison.csv"};const outputs={};for(const [k,p] of Object.entries(names))outputs[k]=fs.readFileSync(path.join(out,p),'utf8');console.log(JSON.stringify(independent(input,outputs),null,2));
