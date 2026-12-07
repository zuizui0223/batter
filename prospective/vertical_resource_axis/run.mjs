// Node.js 18+: node run.mjs <resource.csv> <height.csv> > result.json
// Replays the saved exploratory comparison; inputs are exact Git blobs.
import fs from 'node:fs';
import crypto from 'node:crypto';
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
  }
];
const bufs=process.argv.slice(2).map(p=>fs.readFileSync(p));
if(bufs.length!==2)throw Error('two inputs required');
for(let i=0;i<2;i++){const b=bufs[i],sha=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');if(sha!==sources[i].sha)throw Error('source SHA mismatch '+i)}
function analyse(resourceCSV,heightCSV){
 function csv(s){let ls=s.trim().split(/\r?\n/),parse=l=>l.split(",").map(x=>x.replace(/^"|"$/g,""));let h=parse(ls.shift());return ls.map((l,i)=>{let a=parse(l);if(a.length!==h.length)throw Error("CSV row "+i);return Object.fromEntries(h.map((k,j)=>[k,a[j]]))})}
 const res=csv(resourceCSV),ht=csv(heightCSV),norm=s=>s.toLowerCase().replaceAll("_"," ").trim(),gen=s=>s.split(" ")[0],mean=a=>a.length?a.reduce((x,y)=>x+y,0)/a.length:null;
 const H=new Map(ht.filter(r=>r.method==="capture"&&r.cut==="5").map(r=>[norm(r.species),+r.conditional_mode]));
 const data=res.filter(r=>r.domain==="resource").map(r=>({...r,focal:norm(r.focal),alternative:norm(r.alternative),jaccard:+r.jaccard,coverage:+r.coverage,focal_n:+r.focal_n,alternative_n:+r.alternative_n}));
 const inventory={raw:res.length,resourceRows:data.length,allHeightSpecies:H.size,matchedRows:data.filter(r=>H.has(r.focal)&&H.has(r.alternative)).length};
 const groupBy=(a,key)=>{let m=new Map;for(let r of a){let k=key(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m};
 let seed=8172913;function rand(){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed/4294967296}
 const sign=x=>x>1e-10?1:x< -1e-10?-1:0;
 function calc(lineage,min,restriction,metric,doPerm){
 const all=data.filter(r=>r.lineage===lineage&&r.focal_n>=min&&r.alternative_n>=min&&H.has(r.focal)&&H.has(r.alternative));
 const species=[...new Set(all.flatMap(r=>[r.focal,r.alternative]))].sort(),ix=new Map(species.map((s,i)=>[s,i])),heights=species.map(s=>H.get(s));
 const keys=new Set();for(let r of all){let k=[r.group,r.area,r.focal,r.alternative].join("|");if(keys.has(k))throw Error("duplicate "+k);keys.add(k)}
 const blocks=[];for(const [k,v] of groupBy(all,r=>[r.group,r.area,r.focal].join("|"))){if(v.length<3)continue;let comps=[];for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++){const a=v[i],b=v[j],ga=gen(a.focal)===gen(a.alternative),gb=gen(b.focal)===gen(b.alternative);if(restriction==="cross"&&(ga||gb))continue;if(restriction==="same"&&(!ga||!gb))continue;const s=sign(a[metric]-b[metric]);if(!s)continue;comps.push([ix.get(a.focal),ix.get(a.alternative),ix.get(b.alternative),s,a[metric]-b[metric]])}
 if(comps.length)blocks.push({group:v[0].group,area:v[0].area,focal:v[0].focal,comps,candidates:v})}
 const G=groupBy(blocks,b=>b.group),weighted=[];
 const counts={rows:all.length,blocks:blocks.length,groups:G.size,areas:new Set(blocks.map(b=>b.area)).size,focals:new Set(blocks.map(b=>b.focal)).size,species:species.length,uniquePairs:new Set(all.map(r=>[r.focal,r.alternative].sort().join("|"))).size,genera:new Set(species.map(gen)).size};
 if(!G.size)return{lineage,min,restriction,metric,counts,status:"NO_SUPPORT",concordance:null,perm:null};
 for(const [g,bb] of G){const F=groupBy(bb,b=>b.focal);for(const [f,ff] of F)for(const b of ff){b.w=1/G.size/F.size/ff.length;for(const c of b.comps)weighted.push([...c,b.w/b.comps.length,g])}}
 counts.comparisons=weighted.length;
 const calcScore=h=>{let s=0;for(const [f,a,b,y,d,w] of weighted)s+=sign(Math.abs(h[f]-h[b])-Math.abs(h[f]-h[a]))*y*w;return s};
 const score=calcScore(heights);let delta=0,ties=0;const gd={};for(const [f,a,b,y,d,w,g] of weighted){let v=sign(Math.abs(heights[f]-heights[b])-Math.abs(heights[f]-heights[a]));delta+=v*d*w;ties+=!v?w:0;gd[g]=(gd[g]??0)+v*y*w*G.size}
 const groupVals=Object.values(gd),loo=groupVals.map((_,i)=>mean(groupVals.filter((_,j)=>i!==j)));
 let perm=null;const sets=[...groupBy(species.map((s,i)=>({s,i})),r=>gen(r.s)).values()].filter(a=>a.length>1).map(a=>a.map(x=>x.i));
 if(doPerm&&sets.length){let nulls=[];for(let k=0;k<1999;k++){let h=heights.slice();for(const s of sets){for(let j=s.length-1;j>0;j--){let i=Math.floor(rand()*(j+1));[h[s[j]],h[s[i]]]=[h[s[i]],h[s[j]]]}}nulls.push(calcScore(h))}let mu=mean(nulls),sorted=nulls.slice().sort((a,b)=>a-b);perm={draws:1999,swappableGenera:sets.length,swappableSpecies:sets.flat().length,nullMean:mu,null95:[sorted[49],sorted[1949]],upperRank:(1+nulls.filter(x=>x>=score-1e-12).length)/2000,lowerRank:(1+nulls.filter(x=>x<=score+1e-12).length)/2000,observedMinusNull:score-mu}}
 let choice=null;if(restriction==="all"){choice={nearest:0,random:0,bestResource:0,nearestIsBest:0};for(const b of blocks){const a=b.candidates,dist=a.map(r=>Math.abs(H.get(r.focal)-H.get(r.alternative))),minD=Math.min(...dist),near=a.filter((r,i)=>Math.abs(dist[i]-minD)<1e-10),best=Math.max(...a.map(r=>r[metric]));choice.nearest+=b.w*mean(near.map(r=>r[metric]));choice.random+=b.w*mean(a.map(r=>r[metric]));choice.bestResource+=b.w*best;choice.nearestIsBest+=b.w*mean(near.map(r=>Math.abs(r[metric]-best)<1e-10?1:0))}}
 return{lineage,min,restriction,metric,counts,status:"EXPLORATORY",concordance:score,probabilityTieHalf:(score+1)/2,nearMinusFar:delta,verticalTieWeight:ties,groupConcordance:gd,leaveOneGroupRange:loo.length>1?[Math.min(...loo),Math.max(...loo)]:null,perm,choice};
 }
 const arms=[];for(const lineage of ["new_world","old_world"]){for(const [min,restriction,metric,p] of [[3,"all","jaccard",true],[3,"cross","jaccard",true],[3,"same","jaccard",false],[1,"all","jaccard",false],[5,"all","jaccard",false],[3,"all","coverage",true]])arms.push(calc(lineage,min,restriction,metric,p))}
 return {inventory,arms};
}
console.log(JSON.stringify({stage:'vertical-resource-axis',date:'2026-12-07',sources,...analyse(...bufs.map(b=>b.toString('utf8')))},null,2));
