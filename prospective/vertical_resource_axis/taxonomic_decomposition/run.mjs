// node run.mjs <eleven pinned inputs in order> > full.json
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
    "path": "prospective/macro_layered_sdm/B64A_TRAIT_SOURCE_AUDIT.csv",
    "sha": "5b624fe4fe857d0fa7c92d834267f927dc2ab1c3"
  },
  {
    "ref": "analysis/vertical-diet-context-20261206",
    "path": "prospective/macro_layered_sdm/B64A_SOURCE_EVIDENCE_WITH_TRAITS.csv",
    "sha": "fd87b8d5a037413bc0a0c8cfd24bbe3544cd067a"
  },
  {
    "ref": "analysis/vertical-niche-ecological-synthesis-20261206",
    "path": "prospective/acoustic_coexistence/range_vertical_species.csv",
    "sha": "dfd542ccdd9ca4a98ba5dd452971b767ecafc727"
  },
  {
    "ref": "analysis/vertical-niche-ecological-synthesis-20261206",
    "path": "prospective/age_vertical_separation/species_effects.csv",
    "sha": "e251d2323b912bf40185619fec11f902a2ad0348"
  },
  {
    "ref": "analysis/el-vertical-niche-turnover-20261206",
    "path": "prospective/voice_vegetation_validation/inputs/conenna_reported_traits.csv",
    "sha": "8a3a615e08a42f15df6baf319bd5393d13d801fa"
  },
  {
    "ref": "analysis/vertical-resource-axis-20261207",
    "path": "prospective/vertical_resource_axis/multidimensional_resource/result.json",
    "sha": "c50701dfd88ac3deed9d78351dc7828fbb37c1c4"
  },
  {
    "ref": "analysis/vertical-resource-axis-20261207",
    "path": "prospective/vertical_resource_axis/multidimensional_resource/primary_predictions.csv",
    "sha": "322c8e69ada85a6ae6104f988d325fc0fb1815b9"
  }
];
const b=process.argv.slice(2).map(p=>fs.readFileSync(p));if(b.length!==11)throw Error('eleven inputs');for(let i=0;i<11;i++)if(crypto.createHash('sha1').update(Buffer.from('blob '+b[i].length+'\0')).update(b[i]).digest('hex')!==sources[i].sha)throw Error('input SHA '+i);
function analyse(...inputs){
const eps=1e-10,req=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce((x,y)=>x+y,0),mean=a=>sum(a)/a.length,uniq=a=>[...new Set(a)],key=(...a)=>a.join("|"),norm=s=>s.normalize("NFKC").toLowerCase().replaceAll("_"," ").replace(/\s+/g," ").trim(),gen=s=>s.split(" ")[0];
function csv(s){let out=[],row=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else v+=c}else if(c==='"')q=true;else if(c===","){row.push(v);v=""}else if(c==="\n"){row.push(v.replace(/\r$/,""));out.push(row);row=[];v=""}else v+=c}if(row.length||v.length){row.push(v);out.push(row)}const h=out.shift();return out.filter(r=>r.length>1).map(r=>{req(r.length===h.length,"csv");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
const gb=(a,f)=>{let m=new Map;for(let r of a){let k=f(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m};
const [R,A,G,S,T,O,M,H,W]=inputs.slice(0,9).map(csv),previous=JSON.parse(inputs[9]),oldRows=csv(inputs[10]),am=new Map(A.map(r=>[r.source_excel_row,r])),gm=new Map(G.map(r=>[key(r["study.id"],r["net.id"]),r])),sm=new Map(S.map(r=>[r.study_id,r]));
req(R.length===1917&&A.length===1917&&G.length===110&&S.length===62&&O.length===386&&oldRows.length===181,"source census");req(am.size===A.length&&gm.size===G.length&&sm.size===S.length,"keys");
const coord=g=>g.latitude===""||g.longitude===""||!Number.isFinite(+g.latitude)||!Number.isFinite(+g.longitude)?"":key(+g.latitude,+g.longitude);
const meta65=G.filter(g=>g.area_status==="UNIQUE").map(g=>({group:g.group,source:sm.get(g["study.id"])?.citation_identity_key||g["study.id"],location:coord(g)}));
let raw=[];for(let r of R){let a=am.get(r.source_excel_row),g=gm.get(key(r["study.id"],r["net.id"])),s=sm.get(r["study.id"]);req(a&&g&&s&&a.bat===r.bat&&a.WCVP_plant_species_name===r.WCVP_plant_species_name,"join");if(r.original_source_status==="ORIGINAL_POSITIVE_UNAMBIGUOUS_CROSSWALK"&&r.has_exact_original_positive_pair==="True"&&a.range_family==="Phyllostomidae"&&g.area_status==="UNIQUE")raw.push({group:g.group,area:g.area,source:s.citation_identity_key||r["study.id"],study:r["study.id"],unit:key(r["study.id"],r["net.id"]),location:coord(g),bat:norm(r.bat),plant:norm(r.WCVP_plant_species_name),status:a.admission_status})}
const par=new Map;function find(x){if(!par.has(x))par.set(x,x);if(par.get(x)!==x)par.set(x,find(par.get(x)));return par.get(x)}function join(a,b){a=find(a);b=find(b);if(a!==b)par.set(b,a)}
for(let r of O){let a="ref:"+r.reference_component;find(a);for(let c of r.RefCodes.split("|").filter(Boolean))join(a,"ref:"+c);if(norm(r.reference_text))join(a,"cite:"+norm(r.reference_text))}
const o=O.map(r=>({group:r.group,area:r.area,source:find("ref:"+r.reference_component),study:r.reference_component,unit:key(find("ref:"+r.reference_component),r.SiteCode),location:r.SiteCode,bat:norm(r.bat),plant:norm(r.accepted_name)}));
const panels={clean:{rows:raw.filter(r=>r.status==="NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED"),meta:meta65},expanded:{rows:raw.filter(r=>["NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED","EXCLUDE_CONFIRMED_PUBLICATION_OVERLAP"].includes(r.status)),meta:meta65},b63:{rows:o,meta:o}};
const pf={fw:"fruit_width_mm",fl:"fruit_length_mm",sw:"seed_width_mm",ht:"plant_max_vegetative_height_m"},P=new Map,B=new Map;
for(let r of T){let k=Object.keys(pf).find(k=>pf[k]===r.field);if(!k)continue;let v=+(k==="ht"?r.qualified_value:r.value_excluding_documented_photographs),p=norm(r.accepted_name);if(!(v>0&&Number.isFinite(v)))continue;if(!P.has(p))P.set(p,{});req(P.get(p)[k]===undefined,"plant trait duplicate");P.get(p)[k]=Math.log(v)}
function put(b,k,v){if(!B.has(b))B.set(b,{});req(B.get(b)[k]===undefined,"bat trait duplicate");B.get(b)[k]=v}
for(let r of M)if(r.mass_method==="Reported"&&+r.mass_g>0)put(norm(r.species),"mass",Math.log(+r.mass_g));for(let r of H)if(r.method==="capture"&&r.cut==="5"&&Number.isFinite(+r.conditional_mode))put(norm(r.species),"height",+r.conditional_mode);for(let r of W)if(+r["aspect.ratio"]>0)put(norm(r.species),"AR",Math.log(+r["aspect.ratio"]));
const bs=["mass","AR","height"],ws=bs.map(b=>key(b,"fw"));
function count(r){return{comparisons:r.length,blocks:uniq(r.map(x=>x.block)).length,groups:uniq(r.map(x=>x.group)).length,areas:uniq(r.map(x=>x.area)).length,sources:uniq(r.map(x=>x.source)).length,units:uniq(r.map(x=>x.unit)).length,bats:uniq(r.flatMap(x=>[x.a,x.b])).length,plants:uniq(r.flatMap(x=>[x.p,x.q])).length,distinctBatPairs:uniq(r.map(x=>key(x.a,x.b))).length}}
const gate=c=>c.groups>=4&&c.bats>=10&&c.sources>=10&&c.blocks>=40;
function weight(r){const g=gb(r,x=>x.group);for(let v of g.values()){let s=gb(v,x=>x.source);for(let v of s.values()){let u=gb(v,x=>x.unit);for(let v of u.values()){let b=gb(v,x=>x.block);for(let v of b.values())for(let r of v)r.w=1/g.size/s.size/u.size/b.size/v.length}}}req(Math.abs(sum(r.map(x=>x.w))-1)<eps,"weight sum")}
function make(p,ps,center){const pv=new Map([...P].filter(([n,v])=>ps.every(k=>Number.isFinite(v[k]))));if(center)for(let n of gb([...pv.keys()],gen).values()){if(n.length<2){for(let x of n)pv.delete(x);continue}let m=Object.fromEntries(ps.map(k=>[k,mean(n.map(x=>pv.get(x)[k]))]));for(let x of n)pv.set(x,Object.fromEntries(ps.map(k=>[k,pv.get(x)[k]-m[k]])))}
let d=[];for(let [u,rr] of gb(p.rows,r=>r.unit)){req(uniq(rr.map(r=>r.group)).length===1&&uniq(rr.map(r=>r.source)).length===1,"unit identity");let bats=[...gb(rr,r=>r.bat)].filter(([b])=>bs.every(k=>Number.isFinite(B.get(b)?.[k]))).map(([b,v])=>[b,new Set(v.map(r=>r.plant))]).sort((a,b)=>a[0].localeCompare(b[0]));for(let i=0;i<bats.length;i++)for(let j=i+1;j<bats.length;j++){let [a,A]=bats[i],[b,Z]=bats[j];for(let p of [...A].filter(n=>!Z.has(n)&&pv.has(n)))for(let q of [...Z].filter(n=>!A.has(n)&&pv.has(n))){let f={};for(let k of bs)f[key(k,"fw")]=(B.get(a)[k]-B.get(b)[k])*(pv.get(p).fw-pv.get(q).fw);d.push({group:rr[0].group,area:rr[0].area,source:rr[0].source,study:rr[0].study,unit:u,location:rr[0].location,block:key(u,a,b),a,b,p,q,f})}}}return d}
const inc=(m,k,n=1)=>m.set(k,(m.get(k)||0)+n),get=(m,k)=>m.get(k)||0;
let maxClosure=0;
function prepare(panel,rows){let cache=new Map,receipts=[];function blocked(gs){let badS=new Set(panel.meta.filter(r=>gs.includes(r.group)).map(r=>r.source)),badL=new Set(panel.meta.filter(r=>gs.includes(r.group)&&r.location).map(r=>r.location));return{keep:r=>!gs.includes(r.group)&&!badS.has(r.source)&&(!r.location||!badL.has(r.location)),badS,badL}}
function external(gs){let k=uniq(gs).sort().join("|");if(cache.has(k))return cache.get(k);let b=blocked(gs),rr=panel.rows.filter(b.keep),u=uniq(rr.map(r=>JSON.stringify([r.source,r.unit,r.bat,gen(r.plant)]))),n=new Map,nb=new Map,np=new Map,ng=new Map,ngp=new Map;for(let s of u){let ar=JSON.parse(s),bat=ar[2],p=ar[3],G=gen(bat);inc(n,key(bat,p));inc(nb,bat);inc(np,p);inc(ng,G);inc(ngp,key(G,p))}
req(sum([...nb.values()])===u.length&&sum([...np.values()])===u.length&&sum([...ng.values()])===u.length&&rr.every(b.keep),"margin/leakage");
const ranked=[...np].sort((a,b)=>b[1]-a[1]||a[0].localeCompare(b[0])),top=k=>new Set(ranked.filter((r,i)=>i<k||r[1]>=(ranked[k-1]?.[1]??Infinity)).map(r=>r[0]));
let c={n,nb,np,ng,ngp,N:u.length,top3:top(3),top5:top(5)};cache.set(k,c);receipts.push({excluded:uniq(gs).sort(),trainGroups:uniq(rr.map(r=>r.group)).sort(),trainSources:uniq(rr.map(r=>r.source)).length,trainLocations:uniq(rr.map(r=>r.location)).length,positiveRows:rr.length,uniqueGenusNetworkLinks:u.length,top3:[...c.top3],top5:[...c.top5],sourceOverlap:0,locationOverlap:0});return c}
function tx(r,c){let a=r.a,b=r.b,p=gen(r.p),q=gen(r.q),N=c.N,nb=x=>get(c.nb,x),n=(x,y)=>get(c.n,key(x,y)),ng=x=>get(c.ng,gen(x)),ngp=(x,y)=>get(c.ngp,key(gen(x),y)),e0=(x,y)=>N?nb(x)*get(c.np,y)/N:0,eg=(x,y)=>ng(x)?nb(x)*ngp(x,y)/ng(x):0,other=x=>x===a?b:a,den=x=>ng(x)-nb(x)-(gen(x)===gen(other(x))?nb(other(x)):0),ec=(x,y)=>den(x)>0?nb(x)*(ngp(x,y)-n(x,y)-(gen(x)===gen(other(x))?n(other(x),y):0))/den(x):e0(x,y);
let D=f=>Math.log1p(f(a,p))+Math.log1p(f(b,q))-Math.log1p(f(a,q))-Math.log1p(f(b,p)),T=D(n),P=D(e0),G=D(eg),C=D(ec);
let f={...r.f,T,P,G,C,g:G-P,s:T-G,c:C-P,t:T-C};maxClosure=Math.max(maxClosure,Math.abs(T-P-f.g-f.s),Math.abs(T-P-f.c-f.t));return{...r,f,strict:den(a)>0&&den(b)>0&&nb(a)>0&&nb(b)>0,congenericSupportA:den(a),congenericSupportB:den(b),nA:nb(a),nB:nb(b),top3:+c.top3.has(p)+ +c.top3.has(q),top5:+c.top5.has(p)+ +c.top5.has(q)}}
let folds=[];for(let g of uniq(rows.map(r=>r.group)).sort()){let b=blocked([g]),tr=rows.filter(b.keep).map(r=>tx(r,external([g,r.group]))),te=rows.filter(r=>r.group===g).map(r=>tx(r,external([g])));req(tr.every(b.keep),"split");folds.push({g,tr,te})}return{folds,receipts}}
function solve(M,b){let n=b.length,a=M.map((r,i)=>[...r,b[i]]);for(let j=0;j<n;j++){let k=j;for(let i=j+1;i<n;i++)if(Math.abs(a[i][j])>Math.abs(a[k][j]))k=i;[a[k],a[j]]=[a[j],a[k]];let d=a[j][j];req(Math.abs(d)>1e-12,"singular");for(let l=j;l<=n;l++)a[j][l]/=d;for(let i=0;i<n;i++)if(i!==j){let f=a[i][j];for(let l=j;l<=n;l++)a[i][l]-=f*a[j][l]}}return a.map(r=>r[n])}
const dot=(a,b)=>sum(a.map((x,i)=>x*b[i])),loss=z=>Math.max(-z,0)+Math.log1p(Math.exp(-Math.abs(z))),prob=z=>z>=0?1/(1+Math.exp(-z)):Math.exp(z)/(1+Math.exp(z)),sgn=z=>z>eps?1:z< -eps?0:.5;
function fit(tr,te,ks){let scale=ks.map(k=>Math.sqrt(sum(tr.map(r=>r.w*r.f[k]**2)))),x=r=>ks.map((k,i)=>scale[i]>eps?r.f[k]/scale[i]:0),X=tr.map(x),W=tr.map(r=>r.w),n=ks.length,lam=.1,b=Array(n).fill(0),iter=0,grad=Infinity;
let obj=b=>sum(X.map((x,i)=>W[i]*loss(dot(x,b))))+.5*lam*dot(b,b);
for(;iter<100;iter++){let gr=b.map(v=>lam*v),h=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?lam:0));for(let i=0;i<X.length;i++){let p=prob(dot(X[i],b)),w=W[i];for(let j=0;j<n;j++){gr[j]-=w*(1-p)*X[i][j];for(let k=0;k<n;k++)h[j][k]+=w*p*(1-p)*X[i][j]*X[i][k]}}grad=Math.max(...gr.map(Math.abs));if(grad<1e-7)break;let d=solve(h,gr),old=obj(b),step=1;while(step>1e-8&&obj(b.map((v,j)=>v-step*d[j]))>old-1e-4*step*dot(gr,d)+1e-14)step/=2;req(step>1e-8,"line search "+grad);b=b.map((v,j)=>v-step*d[j])}
req(iter<100&&grad<1e-7,"convergence "+grad);let z=te.map(r=>dot(x(r),b));return{z,coef:Object.fromEntries(ks.map((k,i)=>[k,b[i]])),rms:Object.fromEntries(ks.map((k,i)=>[k,scale[i]])),iterations:iter,maxGradient:grad,loss:sum(z.map((v,i)=>te[i].w*loss(v))),acc:sum(z.map((v,i)=>te[i].w*sgn(v)))}
}
const models={T:["T"],P:["P"],G:["G"],C:["C"],W:ws,WP:[...ws,"P"],WPG:[...ws,"P","g"],WPGS:[...ws,"P","g","s"],WT:[...ws,"T"],WPC:[...ws,"P","c"],WPCS:[...ws,"P","c","t"]},chance=Math.log(2);
function summarize(pred,fs){let good=fs.filter(f=>f.status==="COMPUTED"),c=count(pred),pass=gate(c);if(!good.length)return null;
let losses=Object.fromEntries(Object.keys(models).map(m=>[m,mean(good.map(f=>f.models[m].loss))])),accuracy=Object.fromEntries(Object.keys(models).map(m=>[m,mean(good.map(f=>f.models[m].acc))]));
function contrast(a,b){let d=good.map(f=>({group:f.group,gain:f.models[a].loss-f.models[b].loss})),avg=mean(d.map(x=>x.gain)),pos=d.filter(x=>x.gain>eps).length,loo=d.length>1?d.map((r,i)=>({group:r.group,gain:mean(d.filter((_,j)=>j!==i).map(x=>x.gain))})):[];return{mean:avg,positive:pos,byGroup:d,loo,screen:pass&&avg>eps&&pos*3>=2*d.length&&loo.every(r=>r.gain>eps)}}
let n=good.length,weighted=pred.map(r=>({...r,weight:r.w/n}));const wsum=sum(weighted.map(r=>r.weight));req(Math.abs(wsum-1)<eps,"held weights");const avg=(a,f)=>sum(a.map(r=>r.weight*f(r)))/sum(a.map(r=>r.weight));
const decomposition=Object.fromEntries(["T","P","G","g","s","C","c","t"].map(k=>[k,{mean:avg(weighted,r=>r.f[k]),meanAbs:avg(weighted,r=>Math.abs(r.f[k])),signAccuracy:avg(weighted,r=>sgn(r.f[k])),nonzeroWeight:avg(weighted,r=>+(Math.abs(r.f[k])>eps))}]));
let totalGain=chance-losses.T;const common={};for(let k of ["top3","top5"]){let strata=[];for(let v=0;v<=2;v++){let a=weighted.filter(r=>r[k]===v),w=sum(a.map(r=>r.weight)),g=sum(a.map(r=>r.weight*(chance-loss(r.z_T))));strata.push({nTop:v,counts:count(a),gate:gate(count(a)),weight:w,lossAdvantage:g,share:Math.abs(totalGain)>eps?g/totalGain:null,loss:w>0?avg(a,r=>loss(r.z_T)):null,accuracy:w>0?avg(a,r=>sgn(r.z_T)):null,lossW:w>0?avg(a,r=>loss(r.z_W)):null,lossWT:w>0?avg(a,r=>loss(r.z_WT)):null})}req(Math.abs(sum(strata.map(r=>r.lossAdvantage))-totalGain)<eps,"strata gain");common[k]=strata}
return{losses,accuracy,contrasts:{margins:contrast("W","WP"),genus:contrast("WP","WPG"),speciesResidual:contrast("WPG","WPGS"),strictGenus:contrast("WP","WPC"),strictResidual:contrast("WPC","WPCS"),originalTaxonomy:contrast("W","WT")},decomposition,strictCoverage:avg(weighted,r=>+r.strict),common,totalGain}}
const designs=[["clean",["fw","sw","ht"],false],["expanded",["fw","sw","ht"],false],["clean",["fw","fl"],false],["clean",["fw"],false],["clean",["fw","sw","ht"],true],["expanded",["fw","sw","ht"],true],["b63",["fw","sw","ht"],false],["b63",["fw"],false]];
let arms=[],predictions=[],replay={};
for(let i=0;i<designs.length;i++){let [pn,ps,center]=designs[i],p=panels[pn],rows=make(p,ps,center),raw=count(rows),{folds,receipts}=prepare(p,rows);
for(let strict of [false,true]){let pred=[],fs=[],strictSupport=[];for(let {g,tr,te} of folds){strictSupport.push({group:g,train:count(tr.filter(r=>r.strict)),test:count(te.filter(r=>r.strict)),allTrain:count(tr),allTest:count(te)});if(strict){tr=tr.filter(r=>r.strict);te=te.filter(r=>r.strict)}tr=tr.map(r=>({...r}));te=te.map(r=>({...r}));if(!te.length||count(tr).blocks<20||count(tr).groups<2){fs.push({group:g,status:"TRAIN_OR_TEST_SUPPORT_STOP",train:count(tr),test:count(te)});continue}weight(tr);weight(te);let fits={};for(let [m,k] of Object.entries(models))fits[m]=fit(tr,te,k);fs.push({group:g,status:"COMPUTED",train:count(tr),test:count(te),models:Object.fromEntries(Object.entries(fits).map(([m,{z,...f}])=>[m,f]))});for(let j=0;j<te.length;j++)pred.push({...te[j],design:i,strictArm:strict,...Object.fromEntries(Object.entries(fits).map(([m,f])=>["z_"+m,f.z[j]]))})}
let c=count(pred),summary=summarize(pred,fs);if(i===0&&!strict){const m=new Map(oldRows.map(r=>[key(r.group,r.block,r.p,r.q),r]));req(m.size===181&&pred.length===181,"primary replay size");let max=0;for(let r of pred){let z=m.get(key(r.group,r.block,r.p,r.q));req(z,"row replay");const f=JSON.parse(z.features);for(let k of ["T",...ws])max=Math.max(max,Math.abs(r.f[k]-f[k]));for(let [u,v] of [["T","T"],["W","W"],["WT","TW"]])max=Math.max(max,Math.abs(r["z_"+u]- +z["z_"+v]));max=Math.max(max,Math.abs(r.w- +z.w))}max=Math.max(max,Math.abs(summary.losses.T-previous.arms[0].summary.losses.T),Math.abs(summary.losses.WT-previous.arms[0].summary.losses.TW));req(max<1e-7,"VRA8 replay "+max);replay={rows:181,maxError:max,status:"PASS"}}
arms.push({design:i,panel:pn,plantTraits:ps,center,strictArm:strict,raw,held:c,status:gate(c)?"DESCRIPTIVE_SUPPORT_PASS":"SUPPORT_STOP",summary,folds:fs,strictSupport,sourceAudit:receipts});predictions.push(...pred)}}
return{inventory:{panelRows:Object.fromEntries(Object.entries(panels).map(([k,p])=>[k,p.rows.length]))},replay,maxClosure,arms,predictions}}
console.log(JSON.stringify({stage:'VRA9',sources,...analyse(...b.map(x=>x.toString('utf8')))},null,2));
