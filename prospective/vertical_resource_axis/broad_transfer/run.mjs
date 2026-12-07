// node run.mjs resource.csv height.csv observed.csv > result_full.json
import fs from 'node:fs';import crypto from 'node:crypto';
const sources=[
  {
    "ref": "analysis/macro-resource-profile-20261206",
    "path": "prospective/macro_layered_sdm/mr12_local_pool/full_alternative_area_scores.csv",
    "sha": "55717bfb7ddee5981ebf8bc3aebcf76b8cb76d16"
  },
  {
    "ref": "analysis/vertical-niche-ecological-synthesis-20261206",
    "path": "prospective/age_vertical_separation/species_effects.csv",
    "sha": "e251d2323b912bf40185619fec11f902a2ad0348"
  },
  {
    "ref": "analysis/vertical-diet-context-20261206",
    "path": "prospective/macro_layered_sdm/B63B_SOURCE_EVIDENCE.csv",
    "sha": "fbf8bba15d90f36ef646fffbb69db73ec5f38388"
  }
];
const b=process.argv.slice(2).map(p=>fs.readFileSync(p));if(b.length!==3)throw Error('3 inputs required');for(let i=0;i<3;i++){const sha=crypto.createHash('sha1').update(Buffer.from('blob '+b[i].length+'\0')).update(b[i]).digest('hex');if(sha!==sources[i].sha)throw Error('input mismatch')}
function analyse(rc,hc,oc){
 const eps=1e-10,req=(x,m)=>{if(!x)throw Error(m)},norm=s=>s.toLowerCase().replaceAll("_"," ").trim(),gen=s=>s.split(" ")[0],sum=a=>a.reduce((x,y)=>x+y,0),avg=a=>sum(a)/a.length,uniq=a=>[...new Set(a)],key=(...x)=>x.join("|");
 function csv(s){let out=[],row=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else v+=c}else if(c==='"')q=true;else if(c===","){row.push(v);v=""}else if(c==="\n"){row.push(v.replace(/\r$/,""));out.push(row);row=[];v=""}else v+=c}if(row.length||v.length){row.push(v);out.push(row)}const h=out.shift();return out.filter(r=>r.length>1).map(r=>{req(r.length===h.length,"csv");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
 function gb(a,f){const m=new Map();for(const r of a){let k=f(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m}
 const top=(x,low=false)=>{let v=(low?Math.min:Math.max)(...x);return x.map((a,i)=>Math.abs(a-v)<eps?i:-1).filter(i=>i>=0)};
 const H=new Map(csv(hc).filter(r=>r.method==="capture"&&r.cut==="5").map(r=>[norm(r.species),+r.conditional_mode]));req([...H.values()].every(Number.isFinite),"height values");
 const R=csv(rc).filter(r=>r.domain==="resource"&&r.lineage==="new_world").map(r=>({...r,focal:norm(r.focal),alternative:norm(r.alternative),fn:+r.focal_n,an:+r.alternative_n,s:+r.shared,u:+r.union,full:+r.alternative_full_n,wing:r.wing_supported==="true"&&r.wing_distance!==""?+r.wing_distance:null}));
 const K=new Set(),P=new Map();for(const r of R){let k=key(r.group,r.area,r.focal,r.alternative);req(!K.has(k),"duplicate");K.add(k);req(r.s<=Math.min(r.fn,r.an)&&r.u===r.fn+r.an-r.s,"counts");req(Math.abs(r.s/r.fn-(+r.coverage))<eps&&Math.abs(r.s/r.u-(+r.jaccard))<eps,"score");for(const [sp,n] of [[r.focal,+r.focal_full_n],[r.alternative,r.full]]){let k=key(r.group,sp);req(!P.has(k)||P.get(k)===n,"list drift");P.set(k,n)}}
 const O=csv(oc).map(r=>({...r,bat:norm(r.bat),ref:r.reference_component,site:r.SiteCode}));req(O.length===386,"observed ledger rows");const parents=new Map();
 function find(x){if(!parents.has(x))parents.set(x,x);if(parents.get(x)!==x)parents.set(x,find(parents.get(x)));return parents.get(x)}
 function union(a,b){const x=find(a),y=find(b);if(x!==y)parents.set(y,x)}
 const cite=s=>s.normalize("NFKC").toLowerCase().replace(/\s+/g," ").trim();
 for(const r of O){req(r.ref&&r.site&&r.accepted_id&&r.plant_genus&&r.plant_family,"observed ID");const code="ref:"+r.ref;find(code);for(const c of r.RefCodes.split("|").filter(Boolean))union(code,"ref:"+c);if(cite(r.reference_text))union(code,"cite:"+cite(r.reference_text))}
 for(const r of O)r.component=find("ref:"+r.ref);
 const comp=gb(O,r=>r.component),groups=[...gb(O,r=>r.group).keys()].sort();
 const sourceAudit={rows:O.length,referenceCodes:uniq(O.map(r=>r.ref)).length,connectedComponents:comp.size,sites:uniq(O.map(r=>r.site)).length,groups,bats:uniq(O.map(r=>r.bat)).length,crossGroupComponents:[...comp].filter(([c,v])=>uniq(v.map(r=>r.group)).length>1).map(([c,v])=>({refs:uniq(v.map(r=>r.ref)),groups:uniq(v.map(r=>r.group))}))};
 const metric=(r,m)=>m==="coverage"?r.s/r.fn:m==="jaccard"?r.s/r.u:r.s/Math.max(r.fn,r.an);
 function finish(rows,weighting,counts,label){
  if(!rows.length)return{label,counts:{...counts,folds:0,groups:0},status:"NO_SUPPORT",rows:[]};
  const G=gb(rows,r=>r.group);
  for(const [g,v] of G){if(weighting==="area_first"){const A=gb(v,r=>r.unit);for(const [a,rs] of A)for(const r of rs)r.weight=1/G.size/A.size/rs.length}
   else{const F=gb(v,r=>r.focal);for(const [f,rr] of F){if(label==="B"){const refs=gb(rr,r=>r.ref);for(const [ref,rs] of refs)for(const r of rs)r.weight=1/G.size/F.size/refs.size/rs.length}
   else for(const r of rr)r.weight=1/G.size/F.size/rr.length}}}
  req(Math.abs(sum(rows.map(r=>r.weight))-1)<eps,"weight closure");const methods=Object.keys(rows[0].scores);
  function agg(v){const w=sum(v.map(r=>r.weight)),a={};for(const m of methods){a[m]={};for(const k of ["score","hit","regret"])a[m][k]=sum(v.map(r=>r.weight*r.scores[m][k]))/w;a[m].gainVsRandom=a[m].score-sum(v.map(r=>r.weight*r.scores.random.score))/w}return a}
  const c={...counts,folds:rows.length,groups:G.size,areas:uniq(rows.map(r=>r.area)).length,focals:uniq(rows.map(r=>r.focal)).length,species:uniq(rows.flatMap(r=>[r.focal,...r.candidates])).length,heldSources:label==="B"?uniq(rows.map(r=>r.ref)).length:null,heldSites:label==="B"?uniq(rows.map(r=>r.unit)).length:null,meanCandidates:sum(rows.map(r=>r.weight*r.candidates.length))};
  const pass=c.groups>=4&&c.species>=10&&(label!=="B"||(c.heldSources>=10&&c.folds>=20));
  return{label,counts:c,status:pass?"DESCRIPTIVE_SUPPORT_PASS":"SUPPORT_STOP",summary:agg(rows),group:Object.fromEntries([...G].map(([g,v])=>[g,agg(v)])),leaveOneGroup:G.size>1?Object.fromEntries([...G.keys()].map(g=>[g,agg(rows.filter(r=>r.group!==g))])):{},rows}
 }
 function scored(y,picks,names){const best=Math.max(...y),o={};for(const [m,ii] of Object.entries(picks)){req(ii.length>0,"empty selection");const sc=avg(ii.map(i=>y[i]));o[m]={score:sc,regret:Math.max(0,best-sc),hit:avg(ii.map(i=>Math.abs(y[i]-best)<eps?1:0)),chosen:ii.map(i=>names[i]).join("|")}}return o}
 function A(min,k,wing,weighting,m){
  const d=R.filter(r=>H.has(r.focal)&&H.has(r.alternative)&&r.fn>=min&&r.an>=min&&(!wing||Number.isFinite(r.wing)));
  const bypair=gb(d,r=>key(r.focal,r.alternative)),blocks=gb(d,r=>key(r.group,r.area,r.focal)),rows=[];let small=0,thin=0,trained=0;
  for(const [id,rr] of blocks){if(rr.length<3){small++;continue}const a=[];
   for(const r of rr){const G=gb(bypair.get(key(r.focal,r.alternative)).filter(x=>x.group!==r.group),x=>x.group);if(G.size<k)continue;
    const gvals=[...G.values()];a.push({r,train:avg(gvals.map(v=>avg(v.map(x=>metric(x,m))))),breadth:avg(gvals.map(v=>avg(v.map(x=>x.full)))),groups:G.size,trainGroups:[...G.keys()].sort().join("|")});
   }
   if(a.length<3){thin++;continue}trained+=a.length;
   const r=a[0].r,names=a.map(x=>x.r.alternative),all=names.map((_,i)=>i),same=all.filter(i=>gen(r.focal)===gen(names[i])),y=a.map(x=>metric(x.r,m));
   const picks={random:all,height:top(names.map(n=>Math.abs(H.get(r.focal)-H.get(n))),true),genus:same.length?same:all,breadth:top(a.map(x=>x.breadth)),other_groups:top(a.map(x=>x.train)),oracle:top(y)};
   if(wing)picks.wing=top(a.map(x=>x.r.wing),true);
   rows.push({group:r.group,area:r.area,unit:r.area,focal:r.focal,candidates:names,trainGroupCounts:a.map(x=>x.groups),trainGroups:a.map(x=>x.trainGroups),y,train:a.map(x=>x.train),scores:scored(y,picks,names)});
  }
  return {min,k,wing,weighting,metric:m,...finish(rows,weighting,{eligibleRows:d.length,initialBlocks:blocks.size,tooFewInitialCandidates:small,tooFewTrainedCandidates:thin,matchedCandidateRows:trained},"A")};
 }
 const idSet=(a,rank)=>new Set(a.map(r=>r[rank]));
 const ov=(a,b,m)=>{let s=0;for(const x of a)if(b.has(x))s++;return m==="jaccard"?s/(a.size+b.size-s):s/a.size};
 function B(testMin,trainGroups,channel,rank,m){
  const d=O.filter(r=>channel==="all"||r.sampling_method.trim()==="Feces collection"),rows=[],audit=[];let initial=0,thin=0,eligibleTarget=0,untrained=0,unitCount=0;
  for(const g of groups){
   const heldAll=O.filter(r=>r.group===g),badRefs=new Set(heldAll.map(r=>r.component)),badSites=new Set(heldAll.map(r=>r.site));
   const tr=d.filter(r=>r.group!==g&&!badRefs.has(r.component));req(tr.every(r=>!badRefs.has(r.component)&&!badSites.has(r.site)),"source/site overlap");
   const tests=d.filter(r=>r.group===g),bt=gb(tr,r=>r.bat),train=new Map();
   for(const [b,v] of bt){let ids=idSet(v,"accepted_id"),refs=uniq(v.map(r=>r.component)),gs=uniq(v.map(r=>r.group));if(H.has(b)&&ids.size>=3&&refs.length>=2&&gs.length>=trainGroups)train.set(b,{set:idSet(v,rank),breadth:ids.size,refs,groups:gs})}
   audit.push({group:g,heldRows:tests.length,trainRows:tr.length,trainSources:uniq(tr.map(r=>r.component)).length,heldSources:uniq(tests.map(r=>r.component)).length,eligibleTrainBats:train.size,overlappingSources:0,overlappingSites:0,excludedOtherGroupRows:d.filter(r=>r.group!==g&&badRefs.has(r.component)).length,trainSourceCodes:uniq(tr.map(r=>r.ref)).sort(),heldSourceCodes:uniq(tests.map(r=>r.ref)).sort()});
   for(const [u,rr] of gb(tests,r=>key(r.component,r.site))){unitCount++;const bats=[...gb(rr,r=>r.bat)].filter(([b,v])=>H.has(b)&&idSet(v,"accepted_id").size>=testMin);eligibleTarget+=bats.length;const admitted=bats.filter(([b,v])=>train.has(b));untrained+=bats.length-admitted.length;if(admitted.length<3){thin++;continue}
    for(const [b,v] of admitted){initial++;const F=idSet(v,rank),alts=admitted.filter(([a])=>a!==b),names=alts.map(([a])=>a),all=names.map((_,i)=>i),same=all.filter(i=>gen(b)===gen(names[i])),y=alts.map(([a,z])=>ov(F,idSet(z,rank),m)),ts=names.map(a=>ov(train.get(b).set,train.get(a).set,m));
    const picks={random:all,height:top(names.map(a=>Math.abs(H.get(b)-H.get(a))),true),genus:same.length?same:all,breadth:top(names.map(a=>train.get(a).breadth)),other_groups:top(ts),oracle:top(y)};
    rows.push({group:g,ref:rr[0].component,source:rr[0].ref,unit:u,area:rr[0].area,focal:b,candidates:names,trainGroupCounts:names.map(a=>train.get(a).groups.length),trainGroups:names.map(a=>train.get(a).groups.sort().join("|")),y,train:ts,scores:scored(y,picks,names)});
   }}
  }
  return{testMin,trainGroups,channel,rank,metric:m,sourceAudit:audit,...finish(rows,"focal_first",{eligibleLedgerRows:d.length,testUnits:unitCount,eligibleTargetBatUnits:eligibleTarget,targetBatUnitsWithoutTrain:untrained,tooFewCandidateUnits:thin,matchedFocalUnits:initial},"B")};
 }
 const Aarms=[],Barms=[];
 for(const [min,k,wing,w] of [[3,2,false,"focal_first"],[3,2,true,"focal_first"],[1,2,false,"focal_first"],[5,2,false,"focal_first"],[3,1,false,"focal_first"],[3,3,false,"focal_first"],[3,2,false,"area_first"]])for(const m of ["coverage","jaccard","reciprocal"])Aarms.push(A(min,k,wing,w,m));
 for(const [tm,tg,ch] of [[1,1,"all"],[3,1,"all"],[1,2,"all"],[1,1,"feces"]])for(const [rank,m] of [["accepted_id","coverage"],["plant_genus","coverage"],["plant_family","coverage"],["accepted_id","jaccard"]])Barms.push(B(tm,tg,ch,rank,m));
 const folds=[...Aarms,...Barms].flatMap((a,i)=>a.rows.map(r=>({arm:i,label:a.label,...r})));for(const a of [...Aarms,...Barms])delete a.rows;
 return{inventory:{heightSpecies:H.size,newWorldRows:R.length,sourceAudit},Aarms,Barms,folds};
}
console.log(JSON.stringify({stage:'VRA4',sources,...analyse(...b.map(x=>x.toString('utf8')))},null,2));
