// node run.mjs resource.csv height.csv environment.csv > result_full.json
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
const b=process.argv.slice(2).map(p=>fs.readFileSync(p));if(b.length!==3)throw Error('3 inputs required');for(let i=0;i<3;i++){const sha=crypto.createHash('sha1').update(Buffer.from('blob '+b[i].length+'\0')).update(b[i]).digest('hex');if(sha!==sources[i].sha)throw Error('input mismatch')}
function analyse(rc,hc,ec){
 const eps=1e-10,req=(a,m)=>{if(!a)throw Error(m)},norm=s=>s.toLowerCase().replaceAll("_"," ").trim(),gen=s=>s.split(" ")[0],sum=a=>a.reduce((x,y)=>x+y,0),mean=a=>sum(a)/a.length,uniq=a=>[...new Set(a)],key=(...x)=>x.join("|");
 function csv(s){const ls=s.trim().split(/\r?\n/),p=l=>l.split(",").map(v=>v.replace(/^"|"$/g,"")),h=p(ls.shift());return ls.map((l,i)=>{const a=p(l);req(a.length===h.length,"csv "+i);return Object.fromEntries(h.map((k,j)=>[k,a[j]]))})}
 function gb(a,fn){const m=new Map();for(const r of a){const k=fn(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m}
 const H=new Map(csv(hc).filter(r=>r.method==="capture"&&r.cut==="5").map(r=>[norm(r.species),+r.conditional_mode]));
 const E=new Map(csv(ec).map(r=>[r.area,{g:r.level2,x:+r.x,y:+r.y}]));
 req([...E.values()].every(e=>Number.isFinite(e.x)&&Number.isFinite(e.y)),"coordinates");
 const raw=csv(rc).filter(r=>r.domain==="resource"&&r.lineage==="new_world").map(r=>({...r,focal:norm(r.focal),alternative:norm(r.alternative),fn:+r.focal_n,an:+r.alternative_n,s:+r.shared,u:+r.union,full:+r.alternative_full_n,wing:r.wing_supported==="true"&&r.wing_distance!==""?+r.wing_distance:null}));
 const K=new Set(),P=new Map();for(const r of raw){let k=key(r.group,r.area,r.focal,r.alternative);req(!K.has(k),"duplicate");K.add(k);req(r.s<=Math.min(r.fn,r.an)&&r.u===r.fn+r.an-r.s,"counts");req(Math.abs(r.s/r.fn-(+r.coverage))<eps&&Math.abs(r.s/r.u-(+r.jaccard))<eps,"score");if(E.has(r.area))req(E.get(r.area).g===r.group,"group");
 for(const [sp,n] of [[r.focal,+r.focal_full_n],[r.alternative,r.full]]){let k=key(r.group,sp);req(!P.has(k)||P.get(k)===n,"list size");P.set(k,n)}
 }
 const hmatch=raw.filter(r=>H.has(r.focal)&&H.has(r.alternative)&&E.has(r.area));
 function setup(min,wing){
  const eligible=hmatch.filter(r=>r.fn>=min&&r.an>=min&&(!wing||Number.isFinite(r.wing)));
  const by=gb(eligible,r=>key(r.group,r.focal)),cohorts=[],attr={candidateRows:eligible.length,initialCohorts:by.size,lessThan3Areas:0,lessThan3Common:0,eligibleAreaBlocks:0};
  for(const [k,rs] of by){const A=[...gb(rs,r=>r.area)].filter(([a,v])=>v.length>=3);attr.eligibleAreaBlocks+=A.length;
   if(A.length<3){attr.lessThan3Areas++;continue}
   const common=A[0][1].map(r=>r.alternative).filter(s=>A.every(([a,v])=>v.some(r=>r.alternative===s))).sort();
   if(common.length<3){attr.lessThan3Common++;continue}
   const B=A.map(([a,v])=>({area:a,rows:common.map(s=>v.find(r=>r.alternative===s))}));const first=B[0].rows;
   for(const b of B){req(b.rows.length===common.length,"rectangular");for(let j=0;j<common.length;j++){req(first[j].alternative===b.rows[j].alternative&&first[j].full===b.rows[j].full,"candidate list drift");if(wing)req(Math.abs(first[j].wing-b.rows[j].wing)<eps,"wing drift")}}
   cohorts.push({group:rs[0].group,focal:rs[0].focal,common,B});
  }
  return{cohorts,attr};
 }
 const metric=(r,m)=>m==="coverage"?r.s/r.fn:m==="jaccard"?r.s/r.u:Math.min(r.s/r.fn,r.s/r.an);
 function dis(r){let a=r.s,b=r.fn-a,c=r.an-a,v=Math.min(b,c),total=(b+c)/(2*a+b+c),balanced=a+v>0?v/(a+v):0,residual=total-balanced;req(residual>=-eps&&Math.abs(total-balanced-residual)<eps,"partition");return{total,balanced,residual:Math.max(0,residual)}}
 function calculate(min,wing,weighting,endpoint){
 const {cohorts,attr}=setup(min,wing);const G=gb(cohorts,c=>c.group),rows=[];
 const counts={...attr,cohorts:cohorts.length,groups:G.size,areas:uniq(cohorts.flatMap(c=>c.B.map(b=>b.area))).length,focals:uniq(cohorts.map(c=>c.focal)).length,species:uniq(cohorts.flatMap(c=>[c.focal,...c.common])).length,folds:sum(cohorts.map(c=>c.B.length)),commonCandidateRows:sum(cohorts.map(c=>c.B.length*c.common.length))};
 if(!G.size)return{min,wing,weighting,endpoint,counts,status:"NO_SUPPORT"};
 const top=(a,largest=true)=>{const v=(largest?Math.max:Math.min)(...a);return a.map((x,i)=>Math.abs(x-v)<eps?i:-1).filter(i=>i>=0)};
 const dist=(a,b)=>Math.hypot(E.get(a).x-E.get(b).x,E.get(a).y-E.get(b).y);
 const methods=["random","height","breadth","genus","other_areas","nearest_area","oracle",...(wing?["wing"]:[])];
 for(const [g,cs] of G){
 const ac=new Map();for(const c of cs)for(const b of c.B)ac.set(b.area,(ac.get(b.area)||0)+1);
 for(const c of cs){const all=c.common.map((_,i)=>i);const height=top(c.common.map(s=>Math.abs(H.get(c.focal)-H.get(s))),false),breadth=top(c.B[0].rows.map(r=>r.full)),same=all.filter(i=>gen(c.focal)===gen(c.common[i]));const widx=wing?top(c.B[0].rows.map(r=>r.wing),false):null;
 for(const held of c.B){const train=c.B.filter(b=>b.area!==held.area);req(train.length>=2,"train areas");const nearest=top(train.map(b=>dist(held.area,b.area)),false).map(i=>train[i]);const trainScore=all.map(i=>mean(train.map(b=>metric(b.rows[i],endpoint)))),nearScore=all.map(i=>mean(nearest.map(b=>metric(b.rows[i],endpoint))));const y=held.rows.map(r=>metric(r,endpoint)),opt=Math.max(...y);
 const picks={random:all,height,breadth,genus:same.length?same:all,other_areas:top(trainScore),nearest_area:top(nearScore),oracle:top(y)};if(wing)picks.wing=widx;
 const w=weighting==="area_first"?1/G.size/ac.size/ac.get(held.area):1/G.size/cs.length/c.B.length;
 const score={};for(const m of methods){const sel=picks[m];req(sel.length>0,"empty selection");const sc=mean(sel.map(i=>y[i])),regret=opt-sc;req(regret>=-eps,"regret");score[m]={score:sc,regret:Math.max(0,regret),hit:mean(sel.map(i=>Math.abs(y[i]-opt)<eps?1:0)),ties:sel.length,chosen:sel.map(i=>c.common[i]).join("|"),...Object.fromEntries(["total","balanced","residual"].map(v=>[v,mean(sel.map(i=>dis(held.rows[i])[v]))]))}}
 rows.push({group:g,focal:c.focal,area:held.area,weight:w,candidates:c.common.length,nTrain:train.length,nNearest:nearest.length,trainAreas:train.map(b=>b.area).join("|"),nearestAreas:nearest.map(b=>b.area).join("|"),scores:score});
 }}}
 req(Math.abs(sum(rows.map(r=>r.weight))-1)<eps,"weight closure");
 function summarize(rs){let W=sum(rs.map(r=>r.weight));let a={};for(const m of methods){a[m]={};for(const v of ["score","regret","hit","ties","total","balanced","residual"])a[m][v]=sum(rs.map(r=>r.weight*r.scores[m][v]))/W;a[m].gainVsRandom=a[m].score-sum(rs.map(r=>r.weight*r.scores.random.score))/W;}
 return a;}
 const summaries=summarize(rows),byGroup=Object.fromEntries([...gb(rows,r=>r.group)].map(([g,rs])=>[g,summarize(rs)]));
 const loo=Object.fromEntries([...G.keys()].map(g=>[g,summarize(rows.filter(r=>r.group!==g))]));
 return{min,wing,weighting,endpoint,status:"EXPLORATORY",counts,summary:summaries,group:byGroup,leaveOneGroup:loo,rows};
 }
 const arms=[];
 for(const [min,wing,w] of [[3,false,"focal_first"],[3,true,"focal_first"],[1,false,"focal_first"],[5,false,"focal_first"],[3,false,"area_first"]])for(const m of ["coverage","jaccard","reciprocal"])arms.push(calculate(min,wing,w,m));
 const folds=arms.flatMap(a=>(a.rows||[]).map(r=>({min:a.min,wing:a.wing,weighting:a.weighting,endpoint:a.endpoint,...r})));for(const a of arms)delete a.rows;
 return{inventory:{rawNewWorld:raw.length,matchedHeight:hmatch.length,environmentAreas:E.size},arms,folds};
}
console.log(JSON.stringify({stage:'VRA3',sources,...analyse(...b.map(x=>x.toString('utf8')))},null,2));
