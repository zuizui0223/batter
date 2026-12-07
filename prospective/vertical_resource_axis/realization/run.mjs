// node run.mjs reconciliation.csv admission.csv geography.csv studies.csv B63.csv height.csv > full.json
import fs from 'node:fs';import crypto from 'node:crypto';const sources=[
  {
    "ref": "analysis/old-world-resource-geography-20261206",
    "path": "prospective/macro_layered_sdm/results/b65a/link_source_reconciliation.csv",
    "sha": "004556a300a1a0dcafc6317d46fc4e828a11c0ae"
  },
  {
    "ref": "analysis/old-world-resource-geography-20261206",
    "path": "prospective/macro_layered_sdm/results/b65a/link_publication_admission.csv",
    "sha": "cc66e204880b917425c9cae5c4fb09abb54a37ef"
  },
  {
    "ref": "analysis/old-world-resource-geography-20261206",
    "path": "prospective/macro_layered_sdm/results/b65a/original_bat_network_geography.csv",
    "sha": "a253fa838f4919f066e172a98d12da8343494625"
  },
  {
    "ref": "analysis/old-world-resource-geography-20261206",
    "path": "prospective/macro_layered_sdm/results/b65a/study_admission_status.csv",
    "sha": "7473b673c0a6f03c326dfa07b980f24ad5c985ee"
  },
  {
    "ref": "analysis/vertical-diet-context-20261206",
    "path": "prospective/macro_layered_sdm/B63B_SOURCE_EVIDENCE.csv",
    "sha": "fbf8bba15d90f36ef646fffbb69db73ec5f38388"
  },
  {
    "ref": "analysis/vertical-niche-ecological-synthesis-20261206",
    "path": "prospective/age_vertical_separation/species_effects.csv",
    "sha": "e251d2323b912bf40185619fec11f902a2ad0348"
  }
];
const b=process.argv.slice(2).map(p=>fs.readFileSync(p));if(b.length!==6)throw Error('six inputs');for(let i=0;i<6;i++){if(crypto.createHash('sha1').update(Buffer.from('blob '+b[i].length+'\0')).update(b[i]).digest('hex')!==sources[i].sha)throw Error('input SHA '+i)}
function analyse(...inputs){
const eps=1e-10,req=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce((x,y)=>x+y,0),mean=a=>sum(a)/a.length,uniq=a=>[...new Set(a)],key=(...a)=>a.join("|"),norm=s=>s.normalize("NFKC").toLowerCase().replaceAll("_"," ").replace(/\s+/g," ").trim(),gen=s=>s.split(" ")[0];
function csv(s){let out=[],row=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else v+=c}else if(c==='"')q=true;else if(c===","){row.push(v);v=""}else if(c==="\n"){row.push(v.replace(/\r$/,""));out.push(row);row=[];v=""}else v+=c}if(row.length||v.length){row.push(v);out.push(row)}const h=out.shift();return out.filter(r=>r.length>1).map(r=>{req(r.length===h.length,"csv");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
const gb=(a,f)=>{const m=new Map;for(const r of a){const k=f(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m};
const [R,A,G,S,O,HR]=inputs.map(csv),H=new Map(HR.filter(r=>r.method==="capture"&&r.cut==="5").map(r=>[norm(r.species),+r.conditional_mode]));
req(R.length===1917&&A.length===1917&&G.length===110&&S.length===62&&O.length===386&&H.size===92,"source census");
const am=new Map(A.map(r=>[r.source_excel_row,r])),gm=new Map(G.map(r=>[key(r["study.id"],r["net.id"]),r])),sm=new Map(S.map(r=>[r.study_id,r]));
req(am.size===A.length&&gm.size===G.length&&sm.size===S.length,"identity keys");
const coord=g=>{if(g.latitude===""||g.longitude===""||!Number.isFinite(+g.latitude)||!Number.isFinite(+g.longitude))return "";return key(+g.latitude,+g.longitude)};
const meta65=G.filter(g=>g.area_status==="UNIQUE").map(g=>({group:g.group,source:sm.get(g["study.id"])?.citation_identity_key||g["study.id"],location:coord(g)}));
const raw65=[];for(const r of R){const a=am.get(r.source_excel_row),g=gm.get(key(r["study.id"],r["net.id"])),st=sm.get(r["study.id"]);req(a&&g&&st&&a.bat===r.bat&&a.WCVP_plant_species_name===r.WCVP_plant_species_name,"source join");const bat=norm(r.bat);if(r.original_source_status!=="ORIGINAL_POSITIVE_UNAMBIGUOUS_CROSSWALK"||r.has_exact_original_positive_pair!=="True"||a.range_family!=="Phyllostomidae"||g.area_status!=="UNIQUE"||!H.has(bat))continue;
const plant=norm(r.WCVP_plant_species_name);req(plant&&g.group&&g.area,"plant geography");
raw65.push({group:g.group,area:g.area,source:st.citation_identity_key||r["study.id"],study:r["study.id"],unit:key(r["study.id"],r["net.id"]),location:coord(g),bat,plant,status:a.admission_status});
}
const par=new Map;function find(x){if(!par.has(x))par.set(x,x);if(par.get(x)!==x)par.set(x,find(par.get(x)));return par.get(x)}function join(a,b){a=find(a);b=find(b);if(a!==b)par.set(b,a)}
for(const r of O){let a="ref:"+r.reference_component;find(a);for(const c of r.RefCodes.split("|").filter(Boolean))join(a,"ref:"+c);if(norm(r.reference_text))join(a,"cite:"+norm(r.reference_text))}
const meta63=O.map(r=>({group:r.group,source:find("ref:"+r.reference_component),location:r.SiteCode}));
const raw63=O.filter(r=>H.has(norm(r.bat))).map(r=>({group:r.group,area:r.area,source:find("ref:"+r.reference_component),study:r.reference_component,unit:key(find("ref:"+r.reference_component),r.SiteCode),location:r.SiteCode,bat:norm(r.bat),plant:r.accepted_id,status:"B63"}));
const panel={
 B65_clean:{rows:raw65.filter(r=>r.status==="NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED"),meta:meta65},
 B65_with_confirmed:{rows:raw65.filter(r=>["NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED","EXCLUDE_CONFIRMED_PUBLICATION_OVERLAP"].includes(r.status)),meta:meta65},
 B63:{rows:raw63,meta:meta63}
};
const counts=d=>({links:d.length,bats:uniq(d.map(r=>r.bat)).length,sources:uniq(d.map(r=>r.source)).length,groups:uniq(d.map(r=>r.group)).length,units:uniq(d.map(r=>r.unit)).length});
const ov=(a,b)=>{let n=0;for(const p of a)if(b.has(p))n++;return{j:n/(a.size+b.size-n),reciprocal:n/Math.max(a.size,b.size),shared:n}};
function makePairs(d,minObs){const p=[];for(const [u,rr] of gb(d,r=>r.unit)){req(uniq(rr.map(r=>r.group)).length===1&&uniq(rr.map(r=>r.source)).length===1,"network identity");const bats=[...gb(rr,r=>r.bat)].map(([b,z])=>[b,new Set(z.map(r=>r.plant))]).filter(([b,a])=>a.size>=minObs).sort((a,b)=>a[0].localeCompare(b[0]));
for(let i=0;i<bats.length;i++)for(let j=i+1;j<bats.length;j++){const [a,x]=bats[i],[b,y]=bats[j],o=ov(x,y);p.push({group:rr[0].group,area:rr[0].area,source:rr[0].source,study:rr[0].study,unit:u,location:rr[0].location,a,b,na:x.size,nb:y.size,y:o.j,reciprocal:o.reciprocal,shared:o.shared})}}
return p}
function setWeights(rows){const gs=gb(rows,r=>r.group);for(const [g,v] of gs){const ss=gb(v,r=>r.source);for(const [s,w] of ss){const uu=gb(w,r=>r.unit);for(const [u,rr] of uu)for(const r of rr)r.w=1/gs.size/ss.size/uu.size/rr.length}}req(Math.abs(sum(rows.map(r=>r.w))-1)<eps,"weights")}
function solve(M,b){let n=b.length,a=M.map((r,i)=>[...r,b[i]]);for(let j=0;j<n;j++){let k=j;for(let i=j+1;i<n;i++)if(Math.abs(a[i][j])>Math.abs(a[k][j]))k=i;[a[k],a[j]]=[a[j],a[k]];let d=a[j][j];req(Math.abs(d)>1e-12,"singular");for(let l=j;l<=n;l++)a[j][l]/=d;for(let i=0;i<n;i++)if(i!==j){let f=a[i][j];for(let l=j;l<=n;l++)a[i][l]-=f*a[j][l]}}return a.map(r=>r[n])}
const methods=["B0","R","H","RH","RH_I"];
function fit(train,test,lambda,omitCounts,endpoint){
setWeights(train);setWeights(test);
const base=[...(omitCounts?[]:["obsSmall","obsLarge"]),"extSmall","extLarge","sameGenus"],all=[...base,"R","H"];
const stats={};for(const k of all){const m=sum(train.map(r=>r.w*r.x[k])),sd=Math.sqrt(sum(train.map(r=>r.w*(r.x[k]-m)**2)));stats[k]={m,sd}}
const z=(r,k)=>stats[k].sd<eps?0:(r.x[k]-stats[k].m)/stats[k].sd;const ip=r=>z(r,"R")*z(r,"H");let im=sum(train.map(r=>r.w*ip(r))),isd=Math.sqrt(sum(train.map(r=>r.w*(ip(r)-im)**2)));const val=(r,k)=>k==="I"?(isd<eps?0:(ip(r)-im)/isd):z(r,k);
let out={},pred={};for(const m of methods){let fields=[...base,...(["R","RH","RH_I"].includes(m)?["R"]:[]),...(["H","RH","RH_I"].includes(m)?["H"]:[]),...(m==="RH_I"?["I"]:[])];const X=r=>[1,...fields.map(k=>val(r,k))],n=fields.length+1,A=Array.from({length:n},()=>Array(n).fill(0)),b=Array(n).fill(0);
for(const r of train){let x=X(r),y=r[endpoint];for(let i=0;i<n;i++){b[i]+=r.w*x[i]*y;for(let j=0;j<n;j++)A[i][j]+=r.w*x[i]*x[j]}}
for(let j=1;j<n;j++)A[j][j]+=lambda;
const c=solve(A,b),p=test.map(r=>Math.max(0,Math.min(1,sum(X(r).map((x,i)=>x*c[i])))));pred[m]=p;
out[m]={mse:sum(test.map((r,i)=>r.w*(p[i]-r[endpoint])**2)),coefficients:Object.fromEntries(["intercept",...fields].map((k,i)=>[k,c[i]]))};
}return{models:out,pred,stats:{...stats,I:{m:im,sd:isd}}}
}
function prepare(d,meta,obsMin,extMin,refMin){
const pairs=makePairs(d,obsMin),groups=uniq(pairs.map(r=>r.group)).sort(),cache=new Map(),receipts=[];
function blocked(gs){const badS=new Set(meta.filter(r=>gs.includes(r.group)).map(r=>r.source)),badL=new Set(meta.filter(r=>gs.includes(r.group)&&r.location).map(r=>r.location));return {badS,badL,keep:r=>!gs.includes(r.group)&&!badS.has(r.source)&&(!r.location||!badL.has(r.location))}}
function ext(gs){const id=gs.slice().sort().join("|");if(cache.has(id))return cache.get(id);const b=blocked(gs),tr=d.filter(b.keep),p=new Map();
for(const [bat,v] of gb(tr,r=>r.bat)){let plants=new Set(v.map(r=>r.plant)),sources=new Set(v.map(r=>r.source));if(plants.size>=extMin&&sources.size>=refMin)p.set(bat,{plants,sources})}
req(tr.every(r=>!b.badS.has(r.source)&&(!r.location||!b.badL.has(r.location))&&!gs.includes(r.group)),"source split");
cache.set(id,p);receipts.push({held:gs.slice().sort(),trainingRows:tr.length,trainingSources:uniq(tr.map(r=>r.source)).length,trainingGroups:uniq(tr.map(r=>r.group)),trainingLocations:uniq(tr.map(r=>r.location)).length,eligibleBats:p.size,sourceOverlap:0,locationOverlap:0});return p}
function feat(r,e){let a=e.get(r.a),b=e.get(r.b);if(!a||!b)return null;let o=ov(a.plants,b.plants);return {...r,x:{obsSmall:Math.log(Math.min(r.na,r.nb)),obsLarge:Math.log(Math.max(r.na,r.nb)),extSmall:Math.log(Math.min(a.plants.size,b.plants.size)),extLarge:Math.log(Math.max(a.plants.size,b.plants.size)),sameGenus:+(gen(r.a)===gen(r.b)),R:o.j,H:-Math.abs(H.get(r.a)-H.get(r.b))},externalSourcesA:a.sources.size,externalSourcesB:b.sources.size}}
const splits=[];
for(const g of groups){const b=blocked([g]),testRaw=pairs.filter(r=>r.group===g),trainRaw=pairs.filter(b.keep),test=testRaw.map(r=>feat(r,ext([g]))).filter(Boolean),train=trainRaw.map(r=>feat(r,ext([g,r.group]))).filter(Boolean),nTrainGroups=uniq(train.map(r=>r.group)).length;
splits.push({g,train,test,support:{heldRaw:testRaw.length,heldEligible:test.length,trainRaw:trainRaw.length,trainEligible:train.length,trainGroups:nTrainGroups,status:!test.length?"NO_HELD_ROWS":train.length<20||nTrainGroups<2?"TRAIN_SUPPORT_STOP":"COMPUTED"}})
}return{splits,receipts,pairCounts:{rawPairs:pairs.length,rawGroups:groups.length}}
}
const prepared=new Map,arms=[],predictions=[];
function arm(pname,obsMin,extMin,refMin,lambda,omitCounts,endpoint){
const p=panel[pname],id=key(pname,obsMin,extMin,refMin);if(!prepared.has(id))prepared.set(id,prepare(p.rows,p.meta,obsMin,extMin,refMin));const prep=prepared.get(id),folds=[],pr=[];
for(const s of prep.splits){if(s.support.status!=="COMPUTED"){folds.push({group:s.g,...s.support});continue}
const f=fit(s.train,s.test,lambda,omitCounts,endpoint);folds.push({group:s.g,...s.support,models:f.models,stats:f.stats});
for(let i=0;i<s.test.length;i++){let r=s.test[i];pr.push({group:s.g,source:r.source,study:r.study,unit:r.unit,area:r.area,a:r.a,b:r.b,y:r[endpoint],na:r.na,nb:r.nb,weightWithinGroup:r.w,R:r.x.R,H:r.x.H,...Object.fromEntries(methods.map(m=>[m,f.pred[m][i]]))})}}
const good=folds.filter(f=>f.status==="COMPUTED"),c={...prep.pairCounts,heldGroups:good.length,heldPairs:pr.length,species:uniq(pr.flatMap(r=>[r.a,r.b])).length,heldSources:uniq(pr.map(r=>r.source)).length,heldUnits:uniq(pr.map(r=>r.unit)).length};
const gate=c.heldGroups>=4&&c.species>=10&&c.heldSources>=10&&c.heldPairs>=40;
let summary=null;if(good.length){const mse=Object.fromEntries(methods.map(m=>[m,mean(good.map(f=>f.models[m].mse))]));let contrast=(a,b)=>{let vals=good.map(f=>({group:f.group,gain:f.models[a].mse-f.models[b].mse}));return{mean:mean(vals.map(r=>r.gain)),positive:vals.filter(r=>r.gain>eps).length,groups:vals.length,byGroup:vals,loo:vals.length>1?vals.map((r,i)=>({omitted:r.group,gain:mean(vals.filter((_,j)=>i!==j).map(x=>x.gain))})):[]}};
let I=contrast("RH","RH_I"),positiveI=good.filter(f=>f.models.RH_I.coefficients.I>eps).length;summary={mse,resource:contrast("B0","R"),height:contrast("B0","H"),heightGivenResource:contrast("R","RH"),resourceGivenHeight:contrast("H","RH"),interaction:I,positiveInteractionCoefficients:positiveI,interactionScreen:gate&&I.mean>eps&&I.positive*3>=2*I.groups&&I.loo.every(x=>x.gain>eps)&&positiveI*2>good.length}}
const idx=arms.length;predictions.push(...pr.map(r=>({arm:idx,...r})));arms.push({panel:pname,obsMin,extMin,refMin,lambda,omitCounts,endpoint,status:gate?"DESCRIPTIVE_SUPPORT_PASS":"SUPPORT_STOP",counts:c,summary,folds,sourceAudit:prep.receipts});
}
for(const p of ["B65_clean","B65_with_confirmed","B63"]){
arm(p,1,3,2,.1,false,"y");
arm(p,3,3,2,.1,false,"y");
arm(p,1,1,1,.1,false,"y");
arm(p,1,3,2,.1,true,"y");
arm(p,1,3,2,.01,false,"y");
arm(p,1,3,2,1,false,"y");
arm(p,1,3,2,.1,false,"reciprocal");
}
return{inventory:Object.fromEntries(Object.entries(panel).map(([p,v])=>[p,counts(v.rows)])),arms,predictions};
}
console.log(JSON.stringify({stage:'VRA5',sources,...analyse(...b.map(x=>x.toString('utf8')))},null,2));
