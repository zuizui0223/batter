// node run.mjs <7 pinned CSVs in order> > full.json
import fs from 'node:fs';import crypto from 'node:crypto';const sources=[
  {
    "ref": "analysis/vertical-resource-axis-20261207",
    "path": "prospective/vertical_resource_axis/fruit_size_limits/pair_envelopes.csv",
    "sha": "ff08a0e61fb84c3dc0fe37112dc5f21b9b83ca78"
  },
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
    "ref": "analysis/fruit-guild-macro-20261206",
    "path": "prospective/macro_layered_sdm/fg6_results/area_predictors.csv",
    "sha": "ae4984347d5a81e9c16f6e11fd94b12b4f34f8a2"
  }
];
const b=process.argv.slice(2).map(p=>fs.readFileSync(p));if(b.length!==7)throw Error('seven inputs');for(let i=0;i<7;i++)if(crypto.createHash('sha1').update(Buffer.from('blob '+b[i].length+'\0')).update(b[i]).digest('hex')!==sources[i].sha)throw Error('input SHA '+i);
function analyse(...inputs){
const eps=1e-10,req=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce((x,y)=>x+y,0),mean=a=>sum(a)/a.length,uniq=a=>[...new Set(a)],key=(...a)=>a.join("|"),norm=s=>s.normalize("NFKC").toLowerCase().replaceAll("_"," ").replace(/\s+/g," ").trim(),gen=s=>s.split(" ")[0];
function csv(s){let out=[],row=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else v+=c}else if(c==='"')q=true;else if(c===","){row.push(v);v=""}else if(c==="\n"){row.push(v.replace(/\r$/,""));out.push(row);row=[];v=""}else v+=c}if(row.length||v.length){row.push(v);out.push(row)}const h=out.shift();return out.filter(r=>r.length>1).map(r=>{req(r.length===h.length,"csv");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
const gb=(a,f)=>{const m=new Map();for(const r of a){let k=f(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m};
const [D,R,A,G,T,O,E]=inputs.map(csv),am=new Map(A.map(r=>[r.source_excel_row,r])),gm=new Map(G.map(r=>[key(r["study.id"],r["net.id"]),r])),em=new Map(E.map(r=>[r.area,r]));
req(D.length===872&&R.length===1917&&A.length===1917&&G.length===110&&O.length===386,"source census");
const t=T.filter(r=>r.axis==="FRDIAM"&&+r.value_excluding_documented_photographs>0),V=new Map(t.map(r=>[norm(r.accepted_name),+r.value_excluding_documented_photographs])),ID=new Map(t.map(r=>[r.accepted_id,norm(r.accepted_name)])),C=new Set([...gb([...V.keys()],gen)].filter(([g,v])=>v.length>=2).map(([g])=>g));
req(V.size===174&&ID.size===174&&am.size===A.length&&gm.size===G.length&&em.size===E.length,"unique keys");
const b65=[];for(const r of R){const a=am.get(r.source_excel_row),g=gm.get(key(r["study.id"],r["net.id"]));req(a&&g&&a.bat===r.bat&&a.WCVP_plant_species_name===r.WCVP_plant_species_name,"identity");if(r.original_source_status!=="ORIGINAL_POSITIVE_UNAMBIGUOUS_CROSSWALK"||r.has_exact_original_positive_pair!=="True"||a.range_family!=="Phyllostomidae"||g.area_status!=="UNIQUE")continue;b65.push({unit:key(r["study.id"],r["net.id"]),bat:norm(r.bat),plant:norm(r.WCVP_plant_species_name),status:a.admission_status,area:g.area,group:g.group})}
const panels={clean:b65.filter(r=>r.status==="NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED"),expanded:b65.filter(r=>["NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED","EXCLUDE_CONFIRMED_PUBLICATION_OVERLAP"].includes(r.status)),b63:O.map(r=>({unit:key(r.reference_component,r.SiteCode),bat:norm(r.bat),plant:ID.get(r.accepted_id)||norm(r.accepted_name),area:r.area,group:r.group}))};
const maps=Object.fromEntries(Object.entries(panels).map(([k,d])=>[k,gb(d.filter(r=>V.has(r.plant)),r=>r.unit)]));
const armPanel={0:"clean",2:"clean",3:"expanded",5:"expanded",6:"b63",8:"b63",9:"clean",13:"clean"},centered=new Set([2,5,8,13]);
function build(i,minP,minB,threshold){const all=D.filter(r=>+r.arm===i),out=[];let missingEnv=0,thin=0;for(const r of all){const rr=maps[armPanel[i]].get(r.unit);req(rr&&rr.every(z=>z.area===r.area&&z.group===r.group),"unit match");
const pl=b=>uniq(rr.filter(z=>z.bat===b&&(!centered.has(i)||C.has(gen(z.plant)))).map(z=>z.plant));const l=pl(r.large),s=pl(r.small);req(l.length===+r.nLarge&&s.length===+r.nSmall,"target membership "+i+" "+r.unit);
const other=rr.filter(z=>z.bat!==r.large&&z.bat!==r.small),p=uniq(other.map(z=>z.plant)),b=uniq(other.map(z=>z.bat));if(p.length<minP||b.length<minB){thin++;continue}const e=em.get(r.area);if(!e||e.level2!==r.group){missingEnv++;continue}
const frac=x=>mean(x.map(p=>+(V.get(p)<=threshold)));const L=+r.L,U=+r.U,span=+r.span;req(Math.abs(U-L-span)<eps,"span closure");
out.push({arm:i,group:r.group,source:r.source,unit:r.unit,area:r.area,large:r.large,small:r.small,pair:key(r.large,r.small),L,U,span,smallGap:frac(s)-frac(l),largeSmall:frac(l),smallSmall:frac(s),mass:+r.logMassRatio,sameGenus:+(gen(r.large)===gen(r.small)),logPool:Math.log(p.length),context:frac(p),FHD:+e.within_entropy,NPP:+e.npp,nOtherPlants:p.length,nOtherBats:b.length,otherPlants:p.join("|"),largePlants:l.join("|"),smallPlants:s.join("|")})}
return{rows:out,attrition:{input:all.length,thin,missingEnv}}}
function count(r){return{pairs:r.length,groups:uniq(r.map(x=>x.group)).length,areas:uniq(r.map(x=>x.area)).length,sources:uniq(r.map(x=>x.source)).length,units:uniq(r.map(x=>x.unit)).length,bats:uniq(r.flatMap(x=>[x.large,x.small])).length,distinctPairs:uniq(r.map(x=>x.pair)).length}}
function weight(rs){const g=gb(rs,r=>r.group);for(const [k,v] of g){const s=gb(v,r=>r.source);for(const [k,z] of s){const u=gb(z,r=>r.unit);for(const [k,a] of u)for(const r of a)r.w=1/g.size/s.size/u.size/a.length}}req(Math.abs(sum(rs.map(r=>r.w))-1)<eps,"weights")}
function solve(M,b){let n=b.length,a=M.map((r,i)=>[...r,b[i]]);for(let j=0;j<n;j++){let k=j;for(let i=j+1;i<n;i++)if(Math.abs(a[i][j])>Math.abs(a[k][j]))k=i;[a[j],a[k]]=[a[k],a[j]];let d=a[j][j];req(Math.abs(d)>1e-12,"singular");for(let l=j;l<=n;l++)a[j][l]/=d;for(let i=0;i<n;i++)if(i!==j){let f=a[i][j];for(let l=j;l<=n;l++)a[i][l]-=f*a[j][l]}}return a.map(r=>r[n])}
const mods={base:["mass","sameGenus","logPool"],resource:["mass","sameGenus","logPool","context"],forest:["mass","sameGenus","logPool","FHD","NPP"],both:["mass","sameGenus","logPool","context","FHD","NPP"]};
function fit(train,test,y){weight(train);weight(test);let pred={},models={};for(const [m,ks] of Object.entries(mods)){let st=ks.map(k=>{let u=sum(train.map(r=>r.w*r[k]));return{u,s:Math.sqrt(sum(train.map(r=>r.w*(r[k]-u)**2)))}});const x=r=>[1,...ks.map((k,i)=>st[i].s<eps?0:(r[k]-st[i].u)/st[i].s)];let n=ks.length+1,A=Array.from({length:n},()=>Array(n).fill(0)),b=Array(n).fill(0);for(const r of train){let v=x(r);for(let i=0;i<n;i++){b[i]+=r.w*v[i]*r[y];for(let j=0;j<n;j++)A[i][j]+=r.w*v[i]*v[j]}}for(let i=1;i<n;i++)A[i][i]+=.1;let c=solve(A,b);let p=test.map(r=>sum(x(r).map((v,i)=>v*c[i])));if(y==="smallGap")p=p.map(v=>Math.max(-1,Math.min(1,v)));pred[m]=p;models[m]={mse:sum(test.map((r,i)=>r.w*(r[y]-p[i])**2)),coef:Object.fromEntries(["intercept",...ks].map((k,i)=>[k,c[i]]))}}return{models,pred}}
function fixed(rs,y,k){const G=gb(rs,r=>r.pair),P=[...G.values()].filter(v=>uniq(v.map(r=>r.unit)).length>=2&&uniq(v.map(r=>r.source)).length>=2);const d=P.flat(),c={...count(d),repeatedPairs:P.length};if(!d.length)return{status:"SUPPORT_STOP",counts:c,slope:null};
const v=k==="context"?[...new Map(d.map(r=>[key(r.pair,r.unit),r[k]])).values()]:[...new Map(d.map(r=>[r.area,r[k]])).values()];const s=Math.sqrt(mean(v.map(x=>(x-mean(v))**2)));let xx=0,xy=0;for(const a of P){const S=gb(a,r=>r.source),w=a.map(r=>1/P.length/S.size/S.get(r.source).length);let W=sum(w),xm=sum(a.map((r,i)=>w[i]*r[k]))/W,ym=sum(a.map((r,i)=>w[i]*r[y]))/W;for(let i=0;i<a.length;i++){let x=a[i][k]-xm;xx+=w[i]*x*x;xy+=w[i]*x*(a[i][y]-ym)}}let slope=xx>eps?xy/xx*s:null;
return{status:c.repeatedPairs>=10&&c.sources>=10&&c.groups>=4&&slope!==null?"DESCRIPTIVE_SUPPORT_PASS":"SUPPORT_STOP",counts:c,slope,sd:s}}
function calc(i,minP,minB,threshold,y){const {rows,attrition}=build(i,minP,minB,threshold),folds=[],pred=[];for(const [g,v] of gb(rows,r=>r.group)){const tr=rows.filter(r=>r.group!==g).map(r=>({...r})),te=v.map(r=>({...r}));if(tr.length<20||uniq(tr.map(r=>r.group)).length<3){folds.push({group:g,status:"TRAIN_SUPPORT_STOP",train:tr.length,test:te.length});continue}const f=fit(tr,te,y);folds.push({group:g,status:"COMPUTED",train:tr.length,test:te.length,models:f.models});for(let j=0;j<te.length;j++)pred.push({...te[j],response:y,observed:te[j][y],...Object.fromEntries(Object.keys(mods).map(m=>["pred_"+m,f.pred[m][j]]))})}
const good=folds.filter(f=>f.status==="COMPUTED"),c=count(pred),gate=c.groups>=4&&c.bats>=10&&c.sources>=10&&c.pairs>=20;let summary=null;
if(good.length){const mse=Object.fromEntries(Object.keys(mods).map(m=>[m,mean(good.map(f=>f.models[m].mse))]));function contrast(a,b){const v=good.map(f=>({group:f.group,gain:f.models[a].mse-f.models[b].mse}));return{mean:mean(v.map(x=>x.gain)),positive:v.filter(x=>x.gain>eps).length,byGroup:v,loo:v.length>1?v.map((x,i)=>({group:x.group,gain:mean(v.filter((z,j)=>j!==i).map(z=>z.gain))})):[]}}
const resource=contrast("base","resource"),neg=good.filter(f=>f.models.resource.coef.context< -eps).length;
summary={mse,resource,forest:contrast("base","forest"),resourceGivenForest:contrast("forest","both"),forestGivenResource:contrast("resource","both"),negativeContextCoefficients:neg,screen:gate&&resource.mean>eps&&resource.positive*3>=2*good.length&&resource.loo.every(r=>r.gain>eps)&&neg*3>=2*good.length}}
const fixedPair=Object.fromEntries(["context","FHD","NPP"].map(k=>[k,{...fixed(rows,y,k),loo:[...gb(rows,r=>r.group).keys()].map(g=>({omitted:g,...fixed(rows.filter(r=>r.group!==g),y,k)}))}]));
return{arm:i,minP,minB,threshold,response:y,attrition,counts:count(rows),heldCounts:c,status:gate?"DESCRIPTIVE_SUPPORT_PASS":"SUPPORT_STOP",summary,folds,fixedPair,pred}}
const arms=[],predictions=[];const designs=[[0,3,1,10],[2,3,1,10],[3,3,1,10],[5,3,1,10],[6,3,1,10],[8,3,1,10],[9,3,1,10],[13,3,1,10],[0,5,2,10],[0,3,1,5],[0,3,1,15]];
for(const d of designs)for(const y of ["L","U","span","smallGap"]){let a=calc(...d,y),i=arms.length;predictions.push(...a.pred.map(r=>({test:i,...r})));delete a.pred;arms.push(a)}
return{inventory:{fruitWidths:V.size,areaPredictors:E.length,panelRows:Object.fromEntries(Object.entries(panels).map(([p,d])=>[p,d.length]))},arms,predictions}
}
console.log(JSON.stringify({stage:'VRA7',sources,...analyse(...b.map(x=>x.toString('utf8')))},null,2));
