// Reconstruct input census from pinned Vert-Strata-Meta checkout.
const {execFileSync}=require('node:child_process');
function csv(s){let a=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){const c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===','){r.push(v);v=""}else if(c==='\n'){r.push(v.replace(/\r$/,""));a.push(r);r=[];v=""}else v+=c}if(q)throw Error("quote");if(r.length||v){r.push(v.replace(/\r$/,""));a.push(r)}let h=a.shift();return a.filter(x=>x.length>1||x[0]!=="").map(x=>{if(x.length!==h.length)throw Error("width");return Object.fromEntries(h.map((k,i)=>[k,x[i]]))})}
function build(data){
 const sites=csv(data.sites).filter(s=>s.taxa.toLowerCase()==="bats"),plots=csv(data.plots);
 const num=x=>x!==""&&x!==undefined&&x!=="NA"&&Number.isFinite(+x),pos=x=>num(x)&&+x>0,mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
 const exclusions=new Set(["Bernard_2001","Duya_2017","Ingle_1993"]);const panels=[],rejected=[],inventory=[];
 for(const s of sites){
   const original=plots.filter(p=>p.link===s.link),a=original.filter(r=>r.biodiversity_metric==="abundance");
   const b=a.filter(r=>["min_strata_height","max_strata_height","mean_strata_height"].every(k=>num(r[k])));
   let reason=null;
   if(s.method!=="Mist nets")reason="NON_MISTNET_METHOD";
   else if(exclusions.has(s.study_id))reason="PRIOR_ORIGINAL_SOURCE_GEOMETRY_OR_EFFORT_CONFLICT";
   else if(!pos(s.canopy_height))reason="CANOPY_MISSING";
   else if(b.length<2)reason="FEWER_THAN_TWO_PLACED_ABUNDANCE_ROWS";
   let chosen=[],kind=null,correctionRatioSpread=null;
   if(!reason){
    const raw=b.filter(r=>r.biodiversity_metric_specific==="raw"),rates=b.filter(r=>/capture/i.test(r.biodiversity_metric_specific)&&/per|\/net/i.test(r.biodiversity_metric_specific));
    if(raw.length===b.length){chosen=raw;kind="raw_count_divided_by_effort"}
    else if(rates.length===b.length&&new Set(rates.map(r=>r.biodiversity_metric_specific)).size===1){chosen=rates;kind="reported_rate"}
    else{reason="MIXED_OR_UNSUPPORTED_METRIC"}
    if(!reason){
      chosen.sort((x,y)=>+x.min_strata_height-+y.min_strata_height||+x.max_strata_height-+y.max_strata_height);
      const H=+s.canopy_height;
      if(chosen.some((r,i)=>+r.min_strata_height<0||+r.max_strata_height<+r.min_strata_height||+r.max_strata_height>H||Math.abs(+r.mean_strata_height-(+r.min_strata_height+ +r.max_strata_height)/2)>1e-8||(i>0&&(+r.min_strata_height<+chosen[i-1].max_strata_height||(+r.min_strata_height===+chosen[i-1].min_strata_height&&+r.max_strata_height===+chosen[i-1].max_strata_height)))))reason="INCOMPATIBLE_OR_DUPLICATE_HEIGHT_BOUNDS";
      else if(chosen.some(r=>!pos(r.temporal_effort_at_each_height)||!r.temporal_effort_unit||r.temporal_effort_unit==="NA")||new Set(chosen.map(r=>r.temporal_effort_unit)).size!==1)reason="EFFORT_UNITS_OR_VALUES_INCOMPLETE";
      else if(chosen.some(r=>!pos(r.biodiversity_metric_value)))reason="NONPOSITIVE_OR_MISSING_RATE_OR_COUNT";
      else if(kind==="raw_count_divided_by_effort"&&chosen.some(r=>!Number.isInteger(+r.biodiversity_metric_value)))reason="NONINTEGER_RAW_COUNT";
      else if(kind==="raw_count_divided_by_effort"){
        const has=chosen.filter(r=>num(r.subsequent_correction));
        if(has.length&&has.length!==chosen.length)reason="INCOMPLETE_CORRECTION_CHECK";
        if(has.length===chosen.length){
         const q=has.map(r=>+r.subsequent_correction/(+r.biodiversity_metric_value/+r.temporal_effort_at_each_height));
         correctionRatioSpread=Math.max(...q)/Math.min(...q)-1;
         if(q.some(x=>!Number.isFinite(x)||x<=0)||correctionRatioSpread>.02)reason="CORRECTION_RATE_CONFLICT";
        }
      }
    }
   }
   const meta={link:s.link,study:s.study_id,region:s.continent,country:s.country,canopy:num(s.canopy_height)?+s.canopy_height:null,method:s.method,doi:s.doi_link,treatment:s.treatment,original_rows:original.length,abundance_rows:a.length,placed_rows:b.length,unplaced_rows:a.length-b.length};
   inventory.push({...meta,status:reason??"ADMITTED_CURATED_PROXY",kind,correctionRatioSpread});
   if(reason){rejected.push({...meta,reason});continue;}
   const strata=chosen.map(r=>({lo:+r.min_strata_height,hi:+r.max_strata_height,mid:+r.mean_strata_height,original_value:+r.biodiversity_metric_value,metric:r.biodiversity_metric_specific,effort:+r.temporal_effort_at_each_height,effort_unit:r.temporal_effort_unit,correction:r.subsequent_correction,correction_description:r.correction_performed_on_data_in_table,rate:kind==="reported_rate"?+r.biodiversity_metric_value:+r.biodiversity_metric_value/+r.temporal_effort_at_each_height}));
   panels.push({...meta,kind,correctionRatioSpread,strata});
 }
 return {source_counts:{bat_sites:sites.length,bat_studies:new Set(sites.map(s=>s.study_id)).size,bat_plot_rows:plots.filter(p=>sites.some(s=>s.link===p.link)).length,all_site_rows:csv(data.sites).length,all_plot_rows:plots.length},panels,rejected,inventory};
}
const ref="a68a2fca81407800855ea482f94104b425911232",defs={"sites":["data/stripped_data/curation/sites.csv","92004cec07440762aa1182d9d5453a74f0388dd3"],"plots":["data/stripped_data/curation/plots.csv","e045c28885fde7cab99594bc4a6abfd259c27d87"]};
const root=process.argv[2];const data={};for(const [k,[p,s]] of Object.entries(defs)){const a=ref+':'+p;if(execFileSync('git',['-C',root,'rev-parse',a],{encoding:'utf8'}).trim()!==s)throw Error('source pin');data[k]=execFileSync('git',['-C',root,'show',a],{encoding:'utf8',maxBuffer:1e7})};console.log(JSON.stringify(build(data),null,2));
