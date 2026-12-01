const fs=require('fs'),path=require('path'),cp=require('child_process');
function analysis(raw){
 const sum=a=>a.reduce((s,v)=>s+v,0),mean=a=>sum(a)/a.length;
 function parse(s){const l=s.trimEnd().split(/\r?\n/),h=l.shift().split("\t").map(x=>x.trim());if(h.shift()!==""||new Set(h).size!==h.length)throw Error("header");const p=[],c={};for(const line of l){let [k,...v]=line.split("\t").map(x=>x.trim());if(!k||p.includes(k)||v.length!==h.length||v.some(x=>!/^\d+$/.test(x)))throw Error("invalid cell");p.push(k);c[k]=Object.fromEntries(h.map((x,i)=>[x,+v[i]]))}return{bats:h,plants:p,cells:c}}
 const m=raw.slice(0,4).map(parse),bats=[...new Set(m.slice(0,3).flatMap(x=>x.bats))].sort(),plants=[...new Set(m.slice(0,3).flatMap(x=>x.plants))].sort(),get=(a,p,b)=>a.cells[p]?.[b]??0;
 const totals=m.map(x=>sum(plants.flatMap(p=>bats.map(b=>get(x,p,b))))),pairs=plants.flatMap(p=>bats.map(b=>sum(m.slice(0,3).map(x=>get(x,p,b))))).filter(n=>n>0).length;
 if(JSON.stringify(totals)!=="[154,109,61,324]"||pairs!==89||m[3].plants.length!==plants.length||m[3].bats.length!==bats.length)throw Error("source totals");
 for(const p of plants)for(const b of bats)if(sum(m.slice(0,3).map(x=>get(x,p,b)))!==get(m[3],p,b))throw Error("unified mismatch");
 const species=bats.map(b=>({bat:b,genus:b.split("_")[0],counts:m.slice(0,3).map(x=>plants.map(p=>get(x,p,b)))}));
 for(const s of species){s.layers=s.counts.map(sum);s.n=sum(s.layers)}
 function mi(a){const nr=a.length,nc=a[0].length,L=a.map(sum),P=Array.from({length:nc},(_,j)=>sum(a.map(r=>r[j]))),N=sum(L);let I=0;for(let i=0;i<nr;i++)for(let j=0;j<nc;j++){let n=a[i][j];if(n)I+=n/N*Math.log(n*N/(L[i]*P[j]))}let H=-sum(L.filter(n=>n>0).map(n=>n/N*Math.log(n/N)));return {I,H,fraction:H>0?I/H:0}}
 function tv(a){const L=a.map(sum);return .5*sum(a[0].map((v,j)=>Math.abs(v/L[0]-a[1][j]/L[1])))}
 let state=20261201;function rand(){state=(state+0x6D2B79F5)|0;let t=state;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296}
 function nullSampler(a){const L=a.map(sum),P=Array.from({length:a[0].length},(_,j)=>sum(a.map(r=>r[j]))),p=P.flatMap((n,j)=>Array(n).fill(j));return ()=>{let v=p.slice();for(let i=v.length-1;i>0;i--){let j=Math.floor(rand()*(i+1));[v[i],v[j]]=[v[j],v[i]]}let k=0;return L.map(n=>{const r=Array(P.length).fill(0);for(let i=0;i<n;i++)r[v[k++]]++;return r})}}
 const draws=9999;
 function q(a,p){let b=a.slice().sort((x,y)=>x-y);return b[Math.floor(p*(b.length-1))]}
 function analyzeGate(nmin,lmin){
  let elig=species.filter(s=>s.n>=nmin&&s.layers.filter(x=>x>=lmin).length>=2);
  if(!elig.length)return {support:0};
  let info=elig.map(s=>{const o=mi(s.counts),shuf=nullSampler(s.counts),v=Array.from({length:draws},()=>mi(shuf()).I);return {bat:s.bat,n:s.n,layers:s.layers,...o,null_mean:mean(v),null_025:q(v,.025),null_975:q(v,.975),excess:o.I-mean(v),fraction_excess:o.H>0?(o.I-mean(v))/o.H:0,draws:v}});
  const obs=mean(info.map(s=>s.I)),expected=mean(info.map(s=>s.null_mean)),nw=sum(info.map(s=>s.n)),weighted=k=>sum(info.map(s=>s.n*s[k]))/nw;
  const nullDraws=Array.from({length:draws},(_,i)=>mean(info.map(s=>s.draws[i])));
  const pairOut={};for(const [a,b] of [[0,1],[0,2],[1,2]]){
    const prs=elig.filter(s=>s.layers[a]>=lmin&&s.layers[b]>=lmin).map(s=>{const x=[s.counts[a],s.counts[b]],o=tv(x),shuf=nullSampler(x),v=Array.from({length:draws},()=>tv(shuf()));return {bat:s.bat,observed:o,null_mean:mean(v),excess:o-mean(v)}});
    pairOut[`${a}_${b}`]={n_bats:prs.length,observed:prs.length?mean(prs.map(s=>s.observed)):null,null_mean:prs.length?mean(prs.map(s=>s.null_mean)):null,excess:prs.length?mean(prs.map(s=>s.excess)):null,per_bat:prs};
  }
  return {support:elig.length,genera:new Set(elig.map(s=>s.genus)).size,total_occurrences:nw,observed:obs,null_mean:expected,excess:obs-expected,null_025:q(nullDraws,.025),null_975:q(nullDraws,.975),fraction_observed:mean(info.map(s=>s.fraction)),fraction_excess:mean(info.map(s=>s.fraction_excess)),count_weighted:{observed:weighted("I"),null_mean:weighted("null_mean"),excess:weighted("excess"),fraction_excess:weighted("fraction_excess")},leave_one_bat_out_excess:info.map(s=>({excluded:s.bat,excess:mean(info.filter(t=>t!==s).map(t=>t.excess))})),per_bat:info.map(({draws,...r})=>r),pairwise_tv:pairOut};
 }
 const gates={primary:analyzeGate(10,5),sensitivity_relaxed:analyzeGate(5,3),sensitivity_strict:analyzeGate(15,8)};
 const eligible=species.filter(s=>s.n>=10&&s.layers.filter(n=>n>=5).length>=2),genera=[...new Set(eligible.map(x=>x.genus))].sort(),pred=[];
 for(const g of genera){const tr=eligible.filter(s=>s.genus!==g),te=eligible.filter(s=>s.genus===g);const L=Array.from({length:3},(_,i)=>sum(tr.map(s=>s.layers[i]))),N=sum(L),pc=Array.from({length:3},(_,i)=>plants.map((p,j)=>sum(tr.map(s=>s.counts[i][j]))));for(const s of te){let layers=[];for(let i=0;i<3;i++){if(!s.layers[i])continue;let scores={uniform:0,pooled:0,plant:0};for(let j=0;j<plants.length;j++){const n=s.counts[i][j];if(!n)continue;const marg=sum(pc.map(r=>r[j]));const likelihood=L.map((n,k)=>(pc[k][j]+.5)/(n+.5*plants.length));const pr=marg?likelihood[i]/sum(likelihood):1/3;scores.uniform+=n*Math.log(1/3);scores.pooled+=n*Math.log((L[i]+.5)/(N+1.5));scores.plant+=n*Math.log(pr)}for(const k of Object.keys(scores))scores[k]/=s.layers[i];layers.push({layer:i,n:s.layers[i],...scores})}pred.push({genus:g,bat:s.bat,layers,score:Object.fromEntries(["uniform","pooled","plant"].map(k=>[k,mean(layers.map(l=>l[k]))]))})}}
 const byGenus=Object.fromEntries(genera.map(g=>[g,Object.fromEntries(["uniform","pooled","plant"].map(k=>[k,mean(pred.filter(r=>r.genus===g).map(r=>r.score[k]))]))])),overall=Object.fromEntries(["uniform","pooled","plant"].map(k=>[k,mean(Object.values(byGenus).map(r=>r[k]))]));
 return {status:"EXPLORATORY_AGGREGATE_DIAGNOSTIC",source_checks:{totals,pairs,n_bats:bats.length,n_plants:plants.length,exact_unified_match:true,presence_table_not_abundance:true},layers:["understory","subcanopy","canopy"],all_support:species.map(({counts,...s})=>s),gates,predictive:{n_bats:eligible.length,genera,score:overall,plant_minus_uniform:overall.plant-overall.uniform,plant_minus_pooled:overall.plant-overall.pooled,by_genus:byGenus,predictions:pred},randomization:{seed:20261201,draws,unit:"plant occurrences, not independent fecal samples",interpretation:"descriptive finite-margin reference only; no inferential p-values"}};
}
const dir=process.argv[2];if(!dir)throw Error('Usage: node analyse.cjs /path/to/pinned/Bat-fruit-interaction');
const files=["Matriz_sub-bosque.txt","Matriz_sub-dossel.txt","Matriz_dossel.txt","Matriz_tres_estratos.txt","Morcegos_por_estrato.txt"];
const expected=["a2c51fce68cac27f920f5cace74395521db1f6af","9a3fe231f611914a88bb09eb6ecb6d97d294aac2","47676a5696d5d00b869b95aa8a4c0055297410d7","bba476c853eca0602b6321055ec3ce53e2aed60b","fd637da177906e435c3648d28320489153675774"];
for(let i=0;i<files.length;i++){const p=path.join(dir,files[i]);const got=cp.execFileSync('git',['hash-object',p],{encoding:'utf8'}).trim();if(got!==expected[i])throw Error('source blob mismatch '+files[i]);}
console.log(JSON.stringify(analysis(files.map(p=>fs.readFileSync(path.join(dir,p),'utf8'))),null,2));
