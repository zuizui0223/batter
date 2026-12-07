// Node >=18: node run.mjs resource.csv height.csv environment.csv > result_full.json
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
    "ref": "analysis/fruit-guild-macro-20261206",
    "path": "prospective/macro_layered_sdm/fg6_results/area_predictors.csv",
    "sha": "ae4984347d5a81e9c16f6e11fd94b12b4f34f8a2"
  }
];
const b=process.argv.slice(2).map(p=>fs.readFileSync(p));if(b.length!==3)throw Error('3 inputs required');
for(let i=0;i<3;i++){const sha=crypto.createHash('sha1').update(Buffer.from('blob '+b[i].length+'\0')).update(b[i]).digest('hex');if(sha!==sources[i].sha)throw Error('Git blob hash mismatch '+i)}
function analyse(resourceCSV,heightCSV,environmentCSV){
 const req=(x,msg)=>{if(!x)throw Error(msg)},eps=1e-10;
 function csv(s){const ls=s.trim().split(/\r?\n/),p=l=>l.split(",").map(x=>x.replace(/^"|"$/g,"")),h=p(ls.shift());return ls.map((l,i)=>{const a=p(l);req(a.length===h.length,"csv row "+i);return Object.fromEntries(h.map((k,j)=>[k,a[j]]))})}
 const R=csv(resourceCSV),Ht=csv(heightCSV),En=csv(environmentCSV),norm=s=>s.toLowerCase().replaceAll("_"," ").trim(),gen=s=>s.split(" ")[0],sum=a=>a.reduce((x,y)=>x+y,0),mean=a=>sum(a)/a.length,sgn=x=>x>eps?1:x< -eps?-1:0,unique=a=>[...new Set(a)],key=(...x)=>x.join("|");
 const gb=(a,fn)=>{let m=new Map;for(const r of a){const k=fn(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m};
 const hrows=Ht.filter(r=>r.method==="capture"&&r.cut==="5"),H=new Map(hrows.map(r=>[norm(r.species),+r.conditional_mode]));
 req(H.size===hrows.length&&[...H.values()].every(Number.isFinite),"height identities");
 const vars=["within_entropy","RH98","bio1","log_bio12","bio15","horizontal_entropy","npp"];
 const E=new Map(En.map(r=>[r.area,{...r,log_bio12:Math.log(+r.bio12)}]));req(E.size===En.length,"area identity");
 for(const v of E.values())req(vars.every(k=>Number.isFinite(+v[k])),"environment finite");
 const data=R.filter(r=>r.domain==="resource"&&r.lineage==="new_world").map(r=>({...r,focal:norm(r.focal),alternative:norm(r.alternative),jaccard:+r.jaccard,coverage:+r.coverage,focal_n:+r.focal_n,alternative_n:+r.alternative_n}));
 const rawMatched=data.filter(r=>H.has(r.focal)&&H.has(r.alternative));
 const S=new Map(),K=new Set();for(const r of data){
 const k=key(r.group,r.area,r.focal,r.alternative);req(!K.has(k),"duplicate "+k);K.add(k);
 for(const [s,n] of [[r.focal,r.focal_full_n],[r.alternative,r.alternative_full_n]]){let x=key(r.group,s);req(!S.has(x)||S.get(x)===n,"inconsistent full food list size "+x);S.set(x,n)}
 req(Math.abs(r.jaccard-(+r.shared)/(+r.union))<eps,"Jaccard arithmetic");
 if(E.has(r.area))req(E.get(r.area).level2===r.group,"area group mismatch "+r.area);
 }
 const inv={sourceRows:R.length,newWorldResourceRows:data.length,matchedHeightRows:rawMatched.length,matchedEnvironmentRows:rawMatched.filter(r=>E.has(r.area)).length,missingEnvironmentAreas:unique(rawMatched.filter(r=>!E.has(r.area)).map(r=>r.area)),environmentAreas:E.size,heightSpecies:H.size};
 // Weighted least squares after fixed triplet demeaning. Gaussian elimination with pivoting.
 function solve(A,b){const n=b.length,M=A.map((r,i)=>[...r,b[i]]);let piv=[];for(let j=0;j<n;j++){let i=j;for(let k=j+1;k<n;k++)if(Math.abs(M[k][j])>Math.abs(M[i][j]))i=k;[M[j],M[i]]=[M[i],M[j]];let d=M[j][j];if(Math.abs(d)<1e-12)return{status:"RANK_STOP",rank:j};piv.push(Math.abs(d));for(let k=j;k<=n;k++)M[j][k]/=d;for(let i=0;i<n;i++)if(i!==j){let f=M[i][j];for(let k=j;k<=n;k++)M[i][k]-=f*M[j][k]}}
 const beta=M.map(r=>r[n]);return{status:"COMPUTED",rank:n,beta,pivotRatio:Math.max(...piv)/Math.min(...piv)}}
 function fit(trips,weighting,subset,adjust){
  const T=trips.filter(t=>!subset||subset.has(t.group)),groups=gb(T,t=>t.group);if(!groups.size)return{status:"NO_SUPPORT"};
  const areas=unique(T.flatMap(t=>t.rows.map(r=>r.area))).sort();
  const stats=Object.fromEntries(vars.map(v=>{let a=areas.map(k=>+E.get(k)[v]),m=mean(a);return[v,{mean:m,sd:Math.sqrt(mean(a.map(x=>(x-m)**2)))}]}));
  const V=adjust?vars:[vars[0]];if(V.some(v=>stats[v].sd<eps))return{status:"CONSTANT_PREDICTOR"};
  const areaWeights=new Map();for(const [g,tt] of groups){const cnt=new Map();for(const t of tt)for(const r of t.rows)cnt.set(r.area,(cnt.get(r.area)||0)+1);for(const [a,n] of cnt)areaWeights.set(key(g,a),1/groups.size/cnt.size/n)}
  let gram=V.map(()=>V.map(()=>0)),rhs=V.map(()=>0),yy=0,weightedRows=0;const weightedTriplets=[];
  for(const [g,tt] of groups){const F=gb(tt,t=>t.focal);for(const [f,ff] of F)for(const t of ff){
    const w=t.rows.map(r=>weighting==="area_first"?areaWeights.get(key(g,r.area)):1/groups.size/F.size/ff.length/t.rows.length);
    const sw=sum(w),y=t.rows.map(r=>r.d),x=t.rows.map(r=>V.map(v=>(+E.get(r.area)[v]-stats[v].mean)/stats[v].sd));
    const ym=sum(y.map((v,i)=>v*w[i]))/sw,xm=V.map((_,j)=>sum(x.map((r,i)=>r[j]*w[i]))/sw);
    for(let i=0;i<t.rows.length;i++){const dy=y[i]-ym,dx=x[i].map((v,j)=>v-xm[j]);yy+=w[i]*dy*dy;weightedRows+=w[i];for(let j=0;j<V.length;j++){rhs[j]+=w[i]*dx[j]*dy;for(let k=0;k<V.length;k++)gram[j][k]+=w[i]*dx[j]*dx[k]}}
    weightedTriplets.push({t,w:sw});
  }}
  const ans=solve(gram,rhs);if(ans.status!=="COMPUTED")return{...ans,nAreas:areas.length,nGroups:groups.size,nTriplets:T.length};
  const r2=yy>eps?sum(ans.beta.map((v,i)=>v*rhs[i]))/yy:null;
  return{...ans,variables:V,coefficients:Object.fromEntries(V.map((v,i)=>[v,ans.beta[i]])),withinR2:r2,nAreas:areas.length,nGroups:groups.size,nTriplets:T.length,weightSum:weightedRows,standardization:stats};
 }
 function arm(min,metric,restriction,weighting){
  const all=rawMatched.filter(r=>r.focal_n>=min&&r.alternative_n>=min&&E.has(r.area));
  let blocks=0,oneAreaComparisons=0;const tripletMap=new Map();
  for(const [k,v] of gb(all,r=>key(r.group,r.area,r.focal))){
   if(v.length<3)continue;blocks++;
   for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++){
    let a=v[i],b=v[j],ag=gen(a.focal)===gen(a.alternative),bg=gen(b.focal)===gen(b.alternative);
    if(restriction==="same"&&(!ag||!bg))continue;if(restriction==="cross"&&(ag||bg))continue;
    const ad=Math.abs(H.get(a.focal)-H.get(a.alternative)),bd=Math.abs(H.get(b.focal)-H.get(b.alternative));if(!sgn(ad-bd))continue;
    const [near,far]=ad<bd?[a,b]:[b,a];oneAreaComparisons++;
    const k=key(a.group,a.focal,near.alternative,far.alternative);
    if(!tripletMap.has(k))tripletMap.set(k,{id:k,group:a.group,focal:a.focal,near:near.alternative,far:far.alternative,rows:[]});
    tripletMap.get(k).rows.push({area:a.area,area_name:a.area_name,nearScore:near[metric],farScore:far[metric],d:near[metric]-far[metric],FHD:+E.get(a.area).within_entropy});
   }
  }
  const trips=[...tripletMap.values()].filter(t=>t.rows.length>=2);
  for(const t of trips)req(unique(t.rows.map(r=>r.area)).length===t.rows.length,"repeated area within triplet");
  const G=gb(trips,t=>t.group),areas=unique(trips.flatMap(t=>t.rows.map(r=>r.area))).sort();
  const counts={candidateRows:all.length,focalAreaBlocks:blocks,initialTripletAreaRows:oneAreaComparisons,initialTriplets:tripletMap.size,repeatedTriplets:trips.length,repeatedTripletAreaRows:sum(trips.map(t=>t.rows.length)),groups:G.size,areas:areas.length,focals:unique(trips.map(t=>t.focal)).length,species:unique(trips.flatMap(t=>[t.focal,t.near,t.far])).length};
  if(!G.size)return{min,metric,restriction,weighting,counts,status:"NO_SUPPORT"};
  const T=[];let rawReversals=0,rawAreaPairReversals=0,rawAreaPairs=0;
  for(const [g,tt] of G){
   const F=gb(tt,t=>t.focal),AC=new Map();for(const t of tt)for(const r of t.rows)AC.set(r.area,(AC.get(r.area)||0)+1);
   for(const [f,ff] of F)for(const t of ff){
    const n=t.rows.length,w=weighting==="area_first"?sum(t.rows.map(r=>1/G.size/AC.size/AC.get(r.area))):1/G.size/F.size/ff.length;
    const ds=t.rows.map(r=>r.d),minD=Math.min(...ds),maxD=Math.max(...ds),rev=minD< -eps&&maxD>eps;
    let flip=0,tie=0,ap=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ap++;const a=sgn(ds[i]),b=sgn(ds[j]);if(a*b===-1)flip++;else if(!a||!b)tie++}
    rawReversals+=+rev;rawAreaPairReversals+=flip;rawAreaPairs+=ap;
    T.push({...t,w,rev:+rev,range:maxD-minD,pairFlip:flip/ap,pairTie:tie/ap,meanD:mean(ds)});
   }
  }
  const W=sum(T.map(t=>t.w));req(Math.abs(W-1)<eps,"weight sum");
  const agg=(a,w)=>sum(a.map(t=>t[w]*t.w))/sum(a.map(t=>t.w));
  const group=Object.fromEntries([...gb(T,t=>t.group)].map(([g,tt])=>[g,{triplets:tt.length,areas:unique(tt.flatMap(t=>t.rows.map(r=>r.area))).length,reversal:agg(tt,"rev"),pairFlip:agg(tt,"pairFlip"),meanRange:agg(tt,"range")}]));
  const unadj=fit(trips,weighting,null,false),adj=fit(trips,weighting,null,true);
  const loo=[...G.keys()].map(g=>({omitted:g,unadjusted:fit(trips,weighting,new Set([...G.keys()].filter(x=>x!==g)),false),adjusted:fit(trips,weighting,new Set([...G.keys()].filter(x=>x!==g)),true)}));
  const example=T.filter(t=>t.rev).sort((a,b)=>b.range-a.range).slice(0,5).map(t=>({group:t.group,focal:t.focal,near:t.near,far:t.far,range:t.range,areas:t.rows.sort((a,b)=>a.d-b.d)}));
  return{min,metric,restriction,weighting,status:"EXPLORATORY",counts,rawReversals,rawAreaPairReversals,rawAreaPairs,reversalFraction:agg(T,"rev"),pairFlipFraction:agg(T,"pairFlip"),pairTieFraction:agg(T,"pairTie"),meanRange:agg(T,"range"),meanD:agg(T,"meanD"),group,unadjusted:unadj,adjusted:adj,leaveOneGroup:loo,examples:example,tripletRows:T.map(t=>({id:t.id,group:t.group,focal:t.focal,near:t.near,far:t.far,w:t.w,rev:t.rev,range:t.range,rows:t.rows}))};
 }
 const arms=[];for(const [m,k,r,w] of [[3,"jaccard","all","triplet_first"],[3,"jaccard","all","area_first"],[1,"jaccard","all","triplet_first"],[5,"jaccard","all","triplet_first"],[3,"coverage","all","triplet_first"],[3,"jaccard","cross","triplet_first"],[3,"jaccard","same","triplet_first"]])arms.push(arm(m,k,r,w));
 const rows=arms[0].tripletRows;for(const a of arms)delete a.tripletRows;
 return{inventory:inv,arms,primaryRows:rows};
}
console.log(JSON.stringify({stage:'VRA2',sources,...analyse(...b.map(x=>x.toString('utf8')))},null,2));
