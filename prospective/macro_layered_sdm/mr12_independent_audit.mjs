// node mr12_audit.mjs <MR12 directory> <result JSON>
import fs from 'node:fs';import path from 'node:path';
function independent(raw){
 function parse(s){const lines=s.trimEnd().split(/\r?\n/).map(l=>l.slice(1,-1).split('","').map(x=>x.replaceAll('""','"'))),h=lines.shift();return lines.map(r=>{if(r.length!==h.length)throw Error("CSV width");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
 const D=Object.fromEntries(Object.entries(raw).filter(([k])=>k!=="result").map(([k,s])=>[k,parse(s)])),R=JSON.parse(raw.result),check={},err={};const EPS=1e-12,TOL=1e-10;
 const key=(...a)=>JSON.stringify(a),n=x=>x===""||x==null?null:Number(x),B=x=>["True","true",true].includes(x),sum=a=>a.reduce((x,y)=>x+y,0),mean=a=>a.length?sum(a)/a.length:null,U=a=>[...new Set(a)],pipe=a=>[...a].sort().join("|"),split=x=>x?x.split("|"):[],gb=(xs,f)=>{const m=new Map();for(const x of xs){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 function eq(k,a,b,label=""){if(typeof b==="number"){const d=Math.abs(Number(a)-b);if(a===""||a==null||!Number.isFinite(d)||d>TOL)throw Error(k+" "+label+" "+a+" != "+b);err[k]=Math.max(err[k]||0,d)}else if(String(a??"")!==String(b??""))throw Error(k+" "+label+" "+a+" != "+b);check[k]=(check[k]||0)+1}
 function one(m,k){const a=m.get(k);if(!a||a.length!==1)throw Error("unique key "+k);return a[0]}
 const full=gb(D.full,r=>r.cohort_id),areas=gb(D.area,r=>r.cohort_id),old=gb(D.areaMetrics,r=>key(r.cohort_id,r.metric,r.area)),cm=gb(D.candidate,r=>key(r.cohort_id,r.metric,r.alternative)),pt=gb(D.point,r=>key(r.cohort_id,r.metric,r.area,r.alternative)),ct=gb(D.cohort,r=>r.cohort_id),recomputed=[];
 for(const [k,v] of Object.entries({cohort:214,area:762,full:4134,areaMetrics:1524,metric:428,candidate:1850,point:6042,summary:64,focal:552,excluded:2092}))eq("counts",D[k].length,v,k);
 for(const m of D.metric){
  const c=one(ct,m.cohort_id),aa=areas.get(m.cohort_id),rr=full.get(m.cohort_id)||[];
  const asets=aa.map(a=>new Set(rr.filter(r=>r.area===a.area).map(r=>r.alternative))),all=U(rr.map(r=>r.alternative)),common=all.filter(x=>asets.every(s=>s.has(x)));
  eq("pool",c.common_alternatives,pipe(common),m.cohort_id);eq("pool",n(c.n_domain_alternatives_union),all.length);eq("pool",n(c.n_source_areas),aa.length);eq("pool",c.source_areas,pipe(aa.map(a=>a.area)));
  const calcScore=r=>m.metric==="coverage"?Number(r.shared)/Number(r.focal_n):Number(r.shared)/Number(r.union);
  let ma=[],mc=[],topsA=[],topsC=[];
  for(const a of aa){
   const x=rr.filter(r=>r.area===a.area),y=x.filter(r=>common.includes(r.alternative)),v=one(old,key(m.cohort_id,m.metric,a.area));
   const top=r=>{if(!r.length)return {v:null,top:[]};const score=r.map(calcScore),k=r.map((x,i)=>m.metric==="coverage"?+x.shared:Math.round(score[i]*1e12)),max=Math.max(...k);return {v:Math.max(...score),top:r.filter((x,i)=>k[i]===max).map(x=>x.alternative)}};
   const A=top(x),C=top(y);
   eq("area",n(v.mA),A.v);eq("area",n(v.mC),C.v);eq("area",n(v.P_area),A.v!==null&&C.v!==null?A.v-C.v:null);eq("area",v.full_local_top_set,pipe(A.top));eq("area",v.common_top_set,pipe(C.top));eq("area",n(v.n_local),x.length);eq("area",n(v.n_common),common.length);ma.push(A.v);mc.push(C.v);topsA.push(A.top);topsC.push(C.top);
   for(const r of y){const p=one(pt,key(m.cohort_id,m.metric,a.area,r.alternative)),s=calcScore(r);eq("point",n(p.score),s);eq("point",n(p.new_loss),A.v-s);eq("point",n(p.old_loss),C.v-s);eq("point",n(p.P_area),A.v-C.v)}
  }
  const complete=ma.every(x=>x!==null),M=complete?mean(ma):null,C=common.length?mean(mc):null;
  const fs=common.map(a=>({alt:a,score:sum(rr.filter(x=>x.alternative===a).map(calcScore))/aa.length})),F=fs.length?Math.max(...fs.map(x=>x.score)):null;
  const P=C===null||M===null?null:M-C,I=C===null?null:C-F,T=F===null||M===null?null:M-F;
  for(const [k,v] of Object.entries({mA:M,mC:C,F,P,I,T}))eq("cohort",n(m[k]),v,m.cohort_id+k);
  const fullJoint=complete?all.filter(a=>topsA.every(t=>t.includes(a))):null,commonJoint=common.filter(a=>topsC.every(t=>t.includes(a)));
  eq("joint",m.full_local_joint_top_set,pipe(fullJoint||[]));eq("joint",m.joint_top_set,pipe(commonJoint));eq("joint",m.joint_transition,!common.length?"no_common_candidate":fullJoint.length?"joint_both":commonJoint.length?"joint_only_common":"no_joint_common");
  for(const f of fs){const r=one(cm,key(m.cohort_id,m.metric,f.alt));eq("candidate",n(r.mean_score),f.score);eq("candidate",n(r.mean_loss),C-f.score);eq("candidate",n(r.total_loss),M-f.score)}
  recomputed.push({...m,M,C,F,P,I,T,local:fullJoint?Number(fullJoint.length>0):null,shared:Number(commonJoint.length>0),lost:commonJoint.length&&!fullJoint.length?1:0});
 }
 for(const s of [...D.summary,...D.focal]){
  const wk="weight_"+s.subset+"_"+s.weighting,rows=recomputed.filter(m=>m.domain===s.domain&&m.lineage===s.lineage&&m.metric===s.metric&&+m[wk]>0&&(!s.focal||m.focal===s.focal)),mass=sum(rows.map(m=>+m[wk]));
  eq("aggregate",n(s.n_cohorts),rows.length);if(!rows.length)continue;const A=f=>sum(rows.map(m=>+m[wk]*f(m)))/mass;
  if(s.focal)eq("aggregate",n(s.inherited_analysis_weight),mass);else eq("aggregate",mass,1);
  const v={full_local_mean_score:A(m=>m.M),common_pool_mean_score:A(m=>m.C),best_fixed_common_score:A(m=>m.F),restriction_loss:A(m=>m.P),fixing_loss:A(m=>m.I),total_loss:A(m=>m.T),full_local_joint_rate:A(m=>m.local),common_joint_rate:A(m=>m.shared),joint_only_common_rate:A(m=>m.lost),no_joint_common_rate:A(m=>1-m.shared),positive_P_rate:A(m=>Number(m.P>EPS))};
  for(const [k,x] of Object.entries(v))eq("aggregate",n(s[k]),x,k);
  eq("aggregate",n(s.restriction_share),v.total_loss>EPS?v.restriction_loss/v.total_loss:null);
 }
 const primary=D.summary.filter(s=>s.domain==="resource"&&s.metric==="coverage"&&s.weighting==="focal_first"&&["informative","representative"].includes(s.subset));
 const ex=recomputed.filter(m=>m.domain==="resource"&&m.metric==="coverage"&&B(m.is_informative)&&m.joint_transition==="joint_only_common").map(m=>({lineage:m.lineage,group:m.group,focal:m.focal,areas:m.source_areas,old_best:m.minimum_mean_set,mA:m.M,mC:m.C,P:m.P,I:m.I,T:m.T}));
 return {status:"PASS",checks:check,total:sum(Object.values(check)),max_error:Math.max(0,...Object.values(err)),errors:err,source:"Independent direct maximum-of-local-scores and maximum-of-common-candidate-mean-scores from saved complete alternative-area records; all 428 cohorts, 64 parent summaries, 552 focal summaries. Same original inputs, not independent ecological data.",primary:primary.map(s=>({lineage:s.lineage,subset:s.subset,n:+s.n_cohorts,P:+s.restriction_loss,I:+s.fixing_loss,T:+s.total_loss,full_joint:+s.full_local_joint_rate,common_joint:+s.common_joint_rate,retained:+s.original_weight_retained})),joint_lost:ex};
}
const [root,result]=process.argv.slice(2);if(!root||!result)throw Error('output directory and result JSON required');const paths={"cohort":"cohort_support.csv","area":"area_support.csv","full":"full_alternative_area_scores.csv","areaMetrics":"metric_area_decomposition.csv","point":"common_pointwise_decomposition.csv","metric":"metric_cohort_decomposition.csv","candidate":"candidate_mean_decomposition.csv","summary":"summary.csv","focal":"focal_summary.csv","excluded":"noncommon_candidate_area_audit.csv"};const raw={result:fs.readFileSync(result,'utf8')};for(const [k,p] of Object.entries(paths))raw[k]=fs.readFileSync(path.join(root,p),'utf8');console.log(JSON.stringify(independent(raw),null,2));
