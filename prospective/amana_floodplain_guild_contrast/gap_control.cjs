// Node CLI: node gap_control.cjs field_inventory.csv observed_species_strategy.csv EXTERNAL_RESULT.json
function gapControl(raw, labels, original) {
const parse=s=>{let [h,...rs]=s.trim().split(/\r?\n/).map(l=>l.split(","));return rs.map(r=>{if(r.length!==h.length)throw Error("CSV width");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})};
const C=["platyrrhinus_helleri","vampyriscus_brocki","uroderma_bilobatum","artibeus_planirostris","artibeus_lituratus","artibeus_obscurus"],U=["rhinophylla_pumilio","carollia_castanea","sturnira_tildae","carollia_perspicillata"],I=parse(labels).filter(r=>r.split_source==="False"&&r.dphy_invertebrate!==""&&+r.dphy_invertebrate===100&&r.dphy_plant!==""&&+r.dphy_plant===0&&r.dphy_vertebrate!==""&&+r.dphy_vertebrate===0).map(r=>r.species).filter(s=>!C.includes(s)&&!U.includes(s)).sort();
const g=Object.fromEntries([...C.map(s=>[s,"C"]),...U.map(s=>[s,"U"]),...I.map(s=>[s,"I"])]);
const avg=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null, varr=a=>a.length>1?a.reduce((s,x)=>s+(x-avg(a))**2,0)/(a.length-1):null;
const rows=parse(raw).filter(r=>r.method==="capture"&&!["Amana","SaltoMorato","PedrasGrandes"].includes(r.forest)).map(r=>({...r,low:+r.low,high:+r.high,records:+r.records,effort:+r.effort_ratio}));
if(rows.some(r=>!Number.isInteger(r.low)||!Number.isInteger(r.high)||r.low<0||r.high<0||r.records!==r.low+r.high||!(r.effort>0)))throw Error("bad count");
function pairs(cut,expanded,omitForest=null,omitSpecies=null){
const all=[...C,...U,...(expanded?I:[])].filter(s=>s!==omitSpecies);
let panels=new Map;for(let r of rows){if(r.records<cut||r.forest===omitForest||!all.includes(r.species))continue;let k=r.forest+"|"+r.condition;if(!panels.has(k))panels.set(k,new Map);if(panels.get(k).has(r.species))throw Error("duplicate");panels.get(k).set(r.species,{...r,y:Math.log((r.high+.5)/(r.low+.5)),v:1/(r.high+.5)+1/(r.low+.5)})}
let out=[];for(let i=0;i<all.length;i++)for(let j=i+1;j<all.length;j++){let a=all[i],b=all[j],by=new Map;for(let m of panels.values()){if(!m.has(a)||!m.has(b))continue;let u=m.get(a),v=m.get(b);if(Math.abs(u.effort-v.effort)>1e-9)throw Error("effort mismatch");if(!by.has(u.forest))by.set(u.forest,[]);by.get(u.forest).push({d:u.y-v.y,v:u.v+v.v})}
let f=[...by].map(([forest,z])=>({forest,d:avg(z.map(x=>x.d)),v:avg(z.map(x=>x.v))})).sort((a,b)=>a.forest.localeCompare(b.forest));if(f.length<3)continue;let d=f.map(r=>r.d),o=varr(d),sv=avg(f.map(r=>r.v));out.push({id:a+"|"+b,a,b,kind:g[a]+g[b],cross:+(g[a]!==g[b]),n:f.length,x:Math.abs(avg(d)),observed:o,sampling:sv,y:o-sv,f})}
return out;
}
function weightedMean(a,k){let w=a.reduce((s,r)=>s+(r.w??1),0);return w?a.reduce((s,r)=>s+(r.w??1)*r[k],0)/w:null}
function fit(a){
 if(new Set(a.map(r=>r.cross)).size<2||a.length<4)return null;
 let X=Array.from({length:3},()=>Array(4).fill(0));for(let r of a){let v=[1,r.cross,r.x],w=r.w??1;for(let i=0;i<3;i++){for(let j=0;j<3;j++)X[i][j]+=w*v[i]*v[j];X[i][3]+=w*v[i]*r.y}}
 for(let i=0;i<3;i++){let k=i;for(let j=i+1;j<3;j++)if(Math.abs(X[j][i])>Math.abs(X[k][i]))k=j;[X[k],X[i]]=[X[i],X[k]];if(Math.abs(X[i][i])<1e-10)return null;let d=X[i][i];X[i]=X[i].map(x=>x/d);for(let j=0;j<3;j++)if(j!==i){let z=X[j][i];X[j]=X[j].map((v,k)=>v-z*X[i][k])}}
 return {intercept:X[0][3],boundary:X[1][3],gap:X[2][3]};
}
function pairWeights(a){let counts={};for(let r of a)counts[r.id]=(counts[r.id]||0)+1;return a.map(r=>({...r,w:1/counts[r.id]}))}
function desc(a){return [0,1].map(c=>{let z=a.filter(r=>r.cross===c);return {rows:z.length,pairs:new Set(z.map(r=>r.id)).size,gap:weightedMean(z,"x"),excess:weightedMean(z,"y"),observed:weightedMean(z,"observed"),range:z.length?[Math.min(...z.map(r=>r.x)),Math.max(...z.map(r=>r.x))]:null}})}
function compare(a,split=false,commonForest=false){
 a=pairWeights(a);let full=desc(a),range=full.every(x=>x.range)?[Math.max(...full.map(x=>x.range[0])),Math.min(...full.map(x=>x.range[1]))]:null;
 let z=range&&range[0]<=range[1]?pairWeights(a.filter(r=>r.x>=range[0]-1e-12&&r.x<=range[1]+1e-12)):[],d=desc(z),cross=z.filter(r=>r.cross),within=z.filter(r=>!r.cross),matches=[];
 for(let r of cross){let eligible=within.filter(t=>(!commonForest||t.held===r.held)&&Math.abs(t.x-r.x)<=.5+1e-12).sort((a,b)=>Math.abs(a.x-r.x)-Math.abs(b.x-r.x)||a.id.localeCompare(b.id));if(eligible.length){let t=eligible[0];matches.push({id:r.id,control:t.id,held:r.held??null,x:r.x,controlX:t.x,y:r.y,controlY:t.y,d:r.y-t.y,dx:r.x-t.x})}}
 matches=pairWeights(matches);
 return {full,fullDifference:full.every(x=>x.excess!==null)?full[1].excess-full[0].excess:null,fullFit:fit(a),range,common:d,commonDifference:d.every(x=>x.excess!==null)?d[1].excess-d[0].excess:null,commonFit:fit(z),matched:{rows:matches.length,pairs:new Set(matches.map(r=>r.id)).size,controls:new Set(matches.map(r=>r.control)).size,difference:weightedMean(matches,"d"),gapDifference:weightedMean(matches,"dx"),crossExcess:weightedMean(matches,"y"),withinExcess:weightedMean(matches,"controlY"),ledger:matches}};
}
function splits(p,minTraining){let a=[];for(let r of p){if(r.n-2<minTraining)continue;for(let i=0;i<r.n;i++)for(let j=i+1;j<r.n;j++){let x=r.f[i],z=r.f[j],t=r.f.filter((_,k)=>k!==i&&k!==j),o=(x.d-z.d)**2/2;a.push({id:r.id,cross:r.cross,x:Math.abs(avg(t.map(v=>v.d))),y:o-(x.v+z.v)/2,observed:o,held:[x.forest,z.forest].join("|")})}}return a}
function arm(cut,expanded,omitF=null,omitS=null){let p=pairs(cut,expanded,omitF,omitS);let r={cut,expanded,n:p.length,species:[...new Set(p.flatMap(r=>[r.a,r.b]))],forests:[...new Set(p.flatMap(r=>r.f.map(x=>x.forest)))],byKind:Object.fromEntries([...new Set(p.map(r=>r.kind))].map(k=>[k,{n:p.filter(r=>r.kind===k).length,gap:avg(p.filter(r=>r.kind===k).map(r=>r.x)),excess:avg(p.filter(r=>r.kind===k).map(r=>r.y))}])),pair:compare(p),split1:compare(splits(p,1),true,true),split2:compare(splits(p,2),true,true),pairs:p.map(({f,...r})=>r)};
if(expanded){let a=p.filter(r=>r.kind==="CU"||r.kind==="CI"||r.kind==="UI").map(r=>({...r,cross:+(r.kind==="CU")}));r.fruitVsOther={pair:compare(a),split1:compare(splits(a,1),true,true),split2:compare(splits(a,2),true,true)}}
return r}
let arms=[arm(5,false),arm(10,false),arm(5,true),arm(10,true)];let checks=0,maxErr=0;for(let k=0;k<2;k++){let a=arms[k],b=original.arms[k];if(a.n!==b.pairs.length)throw Error("pair count mismatch");for(let x of a.pairs){let y=b.pairs.find(p=>x.a===p.a&&x.b===p.b);if(!y||x.n!==y.n||x.cross!==+(y.group==="cross"))throw Error("pair identity");for(let [u,v] of [[x.y,y.excess],[x.observed,y.observed_variance],[x.sampling,y.sampling_variance]]){checks++;maxErr=Math.max(maxErr,Math.abs(u-v))}}}if(maxErr>1e-10)throw Error("original mismatch "+maxErr);
const trim=c=>({n:c.n,pair:{full:c.pair.fullDifference,adjusted:c.pair.fullFit?.boundary??null,common:c.pair.commonFit?.boundary??null,matched:c.pair.matched.difference},split1:{adjusted:c.split1.fullFit?.boundary??null,common:c.split1.commonFit?.boundary??null,matched:c.split1.matched.difference},split2:{adjusted:c.split2.fullFit?.boundary??null,common:c.split2.commonFit?.boundary??null,matched:c.split2.matched.difference}});
const a=arms[0], deletions={forest:a.forests.map(f=>({omit:f,...trim(arm(5,false,f))})),species:a.species.map(s=>({omit:s,...trim(arm(5,false,null,s))}))};
return {source:{inventory:"e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d",labels:"cd6ff6b0c3bddb43e74635995e8fe47d1da34c0c",original:"c6470670c4767aa0e6f41d0a1de76e8592dd43c2"},reproduction:{checks,maxErr},arms,deletions};
}
if(require.main===module){const fs=require('fs');const [a,b,c]=process.argv.slice(2);console.log(JSON.stringify(gapControl(fs.readFileSync(a,'utf8'),fs.readFileSync(b,'utf8'),JSON.parse(fs.readFileSync(c,'utf8'))),null,2));}
module.exports=gapControl;
