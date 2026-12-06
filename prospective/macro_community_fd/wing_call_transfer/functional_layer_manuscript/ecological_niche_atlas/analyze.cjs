// Rebuild in this directory: node analyze.cjs
// Requires Node.js, no additional packages. Inputs are existing integrated tables.
const fs=require('node:fs'),path=require('node:path');
const provenance=[
  {
    "path": "all_pair_layer_transfer/field_inventory.csv",
    "blob": "e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
  },
  {
    "path": "all_pair_layer_transfer/horizontal.csv",
    "blob": "c0ea37cad74cfdd93ce25b1e738347f86698c9b5"
  },
  {
    "path": "global_strategy_layers/observed_species_strategy.csv",
    "blob": "cd6ff6b0c3bddb43e74635995e8fe47d1da34c0c"
  },
  {
    "path": "traits.csv",
    "blob": "4918c802c8eced5472e6e6bf791ee597abd6973f"
  }
];
function analyze(input,provenance){
const csv=s=>{let l=s.trim().split(/\r?\n/),h=l.shift().split(",");return l.map(x=>{let v=x.split(",");if(v.length!==h.length)throw Error("CSV columns: "+x);return Object.fromEntries(v.map((z,i)=>[h[i],z]))})};
const [raw,hor,st,tr]=input.map(csv);
const key=(a,b)=>[a,b].sort().join("|"),hm=new Map(hor.map(x=>[key(x.a,x.b),+x.climate_D])),sm=new Map(st.map(x=>[x.species,x])),tm=new Map(tr.map(x=>[x.species,x]));
const mean=x=>x.length?x.reduce((a,b)=>a+b,0)/x.length:null,group=(a,f)=>{let m=new Map();for(const x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},entropy=p=>p===0||p===1?0:-p*Math.log2(p)-(1-p)*Math.log2(1-p),groups=["foraging_stratum","dphy_plant","dphy_vertebrate","dphy_invertebrate"];
let a=raw.filter(x=>!/pedras/i.test(x.forest)&&x.tree_match==="True"&&+x.records>=5&&+x.effort_ratio>0).map(x=>{let n=Math.min(+x.records,30),h=n*(+x.high)/(+x.records)+.5,l=n*(+x.low)/(+x.records)+.5,p=(h/(+x.effort_ratio))/(h/(+x.effort_ratio)+l);return {...x,q:p,genus:x.species.split("_")[0],strategy:sm.get(x.species),trait:tm.get(x.species)}});
const panels=Array.from(group(a,x=>[x.method,x.forest,x.condition].join("|")).values()).filter(x=>x.length>=2);a=panels.flat();let pairs=[],panelstats=[],missing=0;
for(const g of panels){if(new Set(g.map(x=>x.species)).size!==g.length)throw Error("Duplicate species in panel");let q=mean(g.map(x=>x.q)),I=entropy(q)-mean(g.map(x=>entropy(x.q)));let genus=group(g,x=>x.genus);let IG=entropy(q)-mean(g.map(x=>entropy(mean(genus.get(x.genus).map(v=>v.q)))));let same=g.filter(x=>x.strategy),sI=null,stI=null,fI=null;if(same.length>=2){let mq=mean(same.map(x=>x.q)),I0=entropy(mq)-mean(same.map(x=>entropy(x.q)));const sk=x=>groups.map(k=>x.strategy[k]).join("|");let sg=group(same,sk),fg=group(same,x=>x.strategy.family);sI=I0;stI=entropy(mq)-mean(same.map(x=>entropy(mean(sg.get(sk(x)).map(v=>v.q)))));fI=entropy(mq)-mean(same.map(x=>entropy(mean(fg.get(x.strategy.family).map(v=>v.q)))))}panelstats.push({method:g[0].method,forest:g[0].forest,condition:g[0].condition,n:g.length,I,IG,sI,stI,fI,matched_n:same.length});
for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){let [x,y]=[g[i],g[j]].sort((a,b)=>a.species.localeCompare(b.species)),k=key(x.species,y.species),d=hm.get(k);if(!Number.isFinite(d)){missing++;continue}let sameStrategy=x.strategy&&y.strategy?groups.every(k=>x.strategy[k]===y.strategy[k]):null;pairs.push({method:x.method,forest:x.forest,condition:x.condition,pair:k,D:d,delta:x.q-y.q,gap:Math.abs(x.q-y.q),sameGenus:x.genus===y.genus,sameFamily:x.strategy&&y.strategy?x.strategy.family===y.strategy.family:null,sameStrategy})}}
const pf=Array.from(group(pairs,x=>[x.method,x.forest,x.pair].join("|")).values()).map(g=>({...g[0],condition_count:g.length,condition:"mean",delta:mean(g.map(x=>x.delta)),gap:mean(g.map(x=>x.gap))}));
const forestMean=(rows,f)=>mean(Array.from(group(rows,x=>x.forest).values()).map(v=>mean(v.map(f))));
const metrics=g=>({forests:new Set(g.map(x=>x.forest)).size,uniquePairs:new Set(g.map(x=>x.pair)).size,pairForests:g.length,meanGap:forestMean(g,x=>x.gap),large30:forestMean(g,x=>+(x.gap>=.3)),large50:forestMean(g,x=>+(x.gap>=.5)),small10:forestMean(g,x=>+(x.gap<.1))});
const by={},species=[],speciesForest=[];
for(const m of ["capture","acoustic"]){let rows=pf.filter(x=>x.method===m),pp=panelstats.filter(x=>x.method===m);const sf=Array.from(group(a.filter(x=>x.method===m),x=>x.species+"|"+x.forest).values()).map(g=>({method:m,species:g[0].species,forest:g[0].forest,condition_count:g.length,q:mean(g.map(x=>x.q)),breadth:mean(g.map(x=>2**entropy(x.q)))}));speciesForest.push(...sf);const ss=Array.from(group(sf,x=>x.species).values()).map(g=>{let t=tm.get(g[0].species),s=sm.get(g[0].species);return {method:m,species:g[0].species,forests:g.length,q:mean(g.map(x=>x.q)),breadth:mean(g.map(x=>x.breadth)),range:Math.max(...g.map(x=>x.q))-Math.min(...g.map(x=>x.q)),family:s?.family??"",foraging_stratum:s?.foraging_stratum??"",dphy_plant:s?.dphy_plant??"",dphy_vertebrate:s?.dphy_vertebrate??"",dphy_invertebrate:s?.dphy_invertebrate??"",AR:t?.AR??"",WL_N_m2:t?.WL_N_m2??"",PF:t?.PF??"",duration:t?.duration??"",Band:t?.Band??""}});species.push(...ss);const matched=pp.filter(x=>x.sI!==null);const repeated=Array.from(group(rows.filter(x=>x.D>=.8),x=>x.pair).values()).filter(g=>g.length>=3).map(g=>({pair:g[0].pair,D:g[0].D,n:g.length,meanGap:mean(g.map(x=>x.gap)),minGap:Math.min(...g.map(x=>x.gap)),directionConsistent:g.every(x=>x.delta>0)||g.every(x=>x.delta<0),directionalMean:mean(g.map(x=>x.delta))})).sort((a,b)=>b.meanGap-a.meanGap);
by[m]={species:ss.length,forests:new Set(sf.map(x=>x.forest)).size,panels:pp.length,rows:a.filter(x=>x.method===m).length,all:metrics(rows),climateHigh:metrics(rows.filter(x=>x.D>=.8)),climateLow:metrics(rows.filter(x=>x.D<.8)),sameGenusHigh:metrics(rows.filter(x=>x.D>=.8&&x.sameGenus)),sameStrategyHigh:metrics(rows.filter(x=>x.D>=.8&&x.sameStrategy===true)),differentStrategyHigh:metrics(rows.filter(x=>x.D>=.8&&x.sameStrategy===false)),info:{total:forestMean(pp,x=>x.I),genus:forestMean(pp,x=>x.IG),genusWithin:forestMean(pp,x=>x.I-x.IG),matchedTotal:forestMean(matched,x=>x.sI),strategy:forestMean(matched,x=>x.stI),strategyWithin:forestMean(matched,x=>x.sI-x.stI),family:forestMean(matched,x=>x.fI),matchedForests:new Set(matched.map(x=>x.forest)).size,matchedRows:matched.reduce((n,x)=>n+x.matched_n,0)},repeated:ss.filter(x=>x.forests>=2).length,repeatedMeanRange:mean(ss.filter(x=>x.forests>=2).map(x=>x.range)),breadth:mean(ss.map(x=>x.breadth)),examples:ss.filter(x=>x.forests>=3).sort((x,y)=>x.q-y.q).filter((x,i,g)=>i<3||i>=g.length-3),repeatedHighClimatePairs:repeated.length,repeatedStrongSameDirection:repeated.filter(x=>x.directionConsistent&&x.minGap>=.3).length,highClimateStablePairs:repeated.slice(0,6)}}
return {summary:{provenance,rawRows:raw.length,horizontalRows:hor.length,strategyRows:st.length,eligibleRows:a.length,uniqueSpecies:new Set(a.map(x=>x.species)).size,uniqueForests:new Set(a.map(x=>x.forest)).size,matchedPairConditions:pairs.length,unmatchedPairConditions:missing,by},species,speciesForest,pf,panelstats}
}
const result=analyze(provenance.map(x=>fs.readFileSync(path.join(__dirname,'..',x.path),'utf8')),provenance);
const toc=a=>{let h=Object.keys(a[0]);return h.join(",")+"\n"+a.map(x=>h.map(k=>x[k]===null||x[k]===undefined?"":String(x[k])).join(",")).join("\n")+"\n"};
fs.writeFileSync(path.join(__dirname,'summary.json'),JSON.stringify(result.summary,null,2)+'\n');
for(const [k,n] of Object.entries({species:'species_profiles.csv',speciesForest:'species_forest_profiles.csv',pf:'pair_forest_profiles.csv',panelstats:'panel_decomposition.csv'}))fs.writeFileSync(path.join(__dirname,n),toc(result[k]));
