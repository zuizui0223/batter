function analysis(raw,traits){
 const avg=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null, varr=a=>a.length>1?a.reduce((s,x)=>s+(x-avg(a))**2,0)/(a.length-1):null;
 function parse(s){let [h,...lines]=s.trim().split(/\r?\n/).map(l=>l.split(","));if(lines.some(r=>r.length!==h.length))throw Error("CSV width");return lines.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))}
 const all=parse(raw), t=parse(traits), labels=new Map(t.filter(r=>["OA","EA","ET","NG","NF"].includes(r.guild)).map(r=>[r.species,r.guild]));
 if(new Set(t.map(r=>r.species)).size!==t.length)throw Error("duplicate traits");
 const capture=new Set(all.filter(r=>r.method==="capture").map(r=>r.forest));
 const acoustic=all.filter(r=>r.method==="acoustic").map(r=>({...r,low:+r.low,high:+r.high,records:+r.records,effort:+r.effort_ratio,guild:labels.get(r.species)??null}));
 if(acoustic.some(r=>!Number.isInteger(r.low)||!Number.isInteger(r.high)||r.low<0||r.high<0||r.records!==r.low+r.high||!(r.effort>0)))throw Error("invalid counts");
 const forestSets={all:[...new Set(acoustic.map(r=>r.forest))].sort(),no_capture:[...new Set(acoustic.filter(r=>!capture.has(r.forest)).map(r=>r.forest))].sort(),Europe:["Aargau","Apennines","Bavarian","Belarus_E1","Thayatal"],Neotropics:["Amana","BDFFP","Nouragues"],Nearctic:["Greensboro"]};
 const coverage=Object.fromEntries(Object.entries(forestSets).map(([k,fs])=>[k,{forests:fs,rows:acoustic.filter(r=>fs.includes(r.forest)).length,taxa:new Set(acoustic.filter(r=>fs.includes(r.forest)).map(r=>r.species)).size,eligibleByCut:[5,10].map(cut=>({cut,rows:acoustic.filter(r=>fs.includes(r.forest)&&r.records>=cut&&r.guild).length,taxa:new Set(acoustic.filter(r=>fs.includes(r.forest)&&r.records>=cut&&r.guild).map(r=>r.species)).size,forests:fs.map(f=>({f,n:acoustic.filter(r=>r.forest===f&&r.records>=cut&&r.guild).length}))}))}]));
 function makePairs(fs,cut,broad,omitSpecies=null,omitForest=null){
  const groups=new Map();let effortExcluded=0;
  for(let r of acoustic){if(!fs.includes(r.forest)||r.forest===omitForest||r.species===omitSpecies||r.records<cut||!r.guild)continue;let k=r.forest+"|"+r.condition;if(!groups.has(k))groups.set(k,new Map());let m=groups.get(k);if(m.has(r.species))throw Error("duplicate species panel");m.set(r.species,{...r,y:Math.log((r.high+.5)/(r.low+.5)),v:1/(r.high+.5)+1/(r.low+.5),g:broad?r.guild[0]:r.guild});}
  let sp=[...new Set([...groups.values()].flatMap(m=>[...m.keys()]))].sort(),pairs=[];
  for(let i=0;i<sp.length;i++)for(let j=i+1;j<sp.length;j++){let a=sp[i],b=sp[j],fmap=new Map(),gA,gB;for(let m of groups.values()){let u=m.get(a),v=m.get(b);if(!u||!v)continue;if(Math.abs(u.effort-v.effort)>1e-9){effortExcluded++;continue}gA=u.g;gB=v.g;if(!fmap.has(u.forest))fmap.set(u.forest,[]);fmap.get(u.forest).push({d:u.y-v.y,v:u.v+v.v})}
   let f=[...fmap].map(([forest,z])=>({forest,d:avg(z.map(r=>r.d)),v:avg(z.map(r=>r.v))})).sort((x,y)=>x.forest.localeCompare(y.forest));if(f.length<3)continue;
   let observed=varr(f.map(r=>r.d)),sampling=avg(f.map(r=>r.v)),x=Math.abs(avg(f.map(r=>r.d)));pairs.push({id:a+"|"+b,a,b,kind:[gA,gB].sort().join("-"),cross:+(gA!==gB),n:f.length,x,y:observed-sampling,observed,sampling,f})
  }return {pairs,effortExcluded}
 }
 function weight(a){let n={};for(let r of a)n[r.id]=(n[r.id]??0)+1;return a.map(r=>({...r,w:1/n[r.id]}))}
 function wm(a,k){let w=a.reduce((s,r)=>s+(r.w??1),0);return w?a.reduce((s,r)=>s+(r.w??1)*r[k],0)/w:null}
 function describe(a){return [0,1].map(c=>{let z=a.filter(r=>r.cross===c);return {rows:z.length,pairs:new Set(z.map(r=>r.id)).size,mean_gap:wm(z,"x"),excess:wm(z,"y"),observed:wm(z,"observed"),range:z.length?[Math.min(...z.map(r=>r.x)),Math.max(...z.map(r=>r.x))]:null}})}
 function fit(a){if(a.length<4||new Set(a.map(r=>r.cross)).size<2)return null;let X=Array.from({length:3},()=>Array(4).fill(0));for(let r of a){let x=[1,r.cross,r.x],w=r.w??1;for(let i=0;i<3;i++){for(let j=0;j<3;j++)X[i][j]+=w*x[i]*x[j];X[i][3]+=w*x[i]*r.y}}for(let i=0;i<3;i++){let k=i;for(let j=i+1;j<3;j++)if(Math.abs(X[j][i])>Math.abs(X[k][i]))k=j;[X[i],X[k]]=[X[k],X[i]];let d=X[i][i];if(Math.abs(d)<1e-10)return null;X[i]=X[i].map(x=>x/d);for(let j=0;j<3;j++)if(i!==j){let q=X[j][i];X[j]=X[j].map((x,k)=>x-q*X[i][k])}}return {boundary:X[1][3],gap:X[2][3]}}
 function compare(a,sameHeld=false){a=weight(a);let full=describe(a),range=full.every(r=>r.range)?[Math.max(...full.map(r=>r.range[0])),Math.min(...full.map(r=>r.range[1]))]:null;let z=range&&range[0]<=range[1]?weight(a.filter(r=>r.x>=range[0]-1e-12&&r.x<=range[1]+1e-12)):[],common=describe(z),within=z.filter(r=>!r.cross),matches=[];
 for(let r of z.filter(r=>r.cross)){let t=within.filter(q=>(!sameHeld||q.held===r.held)&&Math.abs(q.x-r.x)<=.5+1e-12).sort((a,b)=>Math.abs(a.x-r.x)-Math.abs(b.x-r.x)||a.id.localeCompare(b.id))[0];if(t)matches.push({id:r.id,control:t.id,held:r.held??null,x:r.x,controlX:t.x,y:r.y,controlY:t.y,d:r.y-t.y,dx:r.x-t.x})}
 matches=weight(matches);
 const diff=d=>d.every(x=>x.excess!==null)?d[1].excess-d[0].excess:null;
 return {full,fullDifference:diff(full),fullFit:fit(a),commonRange:range,common,commonDifference:diff(common),commonFit:fit(z),matched:{rows:matches.length,focal:new Set(matches.map(r=>r.id)).size,controls:new Set(matches.map(r=>r.control)).size,heldForestPairs:new Set(matches.filter(r=>r.held).map(r=>r.held)).size,difference:wm(matches,"d"),gapDifference:wm(matches,"dx"),crossExcess:wm(matches,"y"),withinExcess:wm(matches,"controlY"),ledger:matches}}
 }
 function split(p,k){let a=[];for(let r of p){if(r.n-2<k)continue;for(let i=0;i<r.n;i++)for(let j=i+1;j<r.n;j++){let u=r.f[i],v=r.f[j],train=r.f.filter((_,k)=>k!==i&&k!==j),observed=(u.d-v.d)**2/2;a.push({id:r.id,cross:r.cross,x:Math.abs(avg(train.map(r=>r.d))),y:observed-(u.v+v.v)/2,observed,held:[u.forest,v.forest].join("|")})}}return a}
 function arm(set,cut,broad,omitS=null,omitF=null){let {pairs,effortExcluded}=makePairs(forestSets[set],cut,broad,omitS,omitF);return {set,cut,broad,n:pairs.length,taxa:[...new Set(pairs.flatMap(r=>[r.a,r.b]))],forests:[...new Set(pairs.flatMap(r=>r.f.map(f=>f.forest)))],effortExcluded,byKind:Object.fromEntries([...new Set(pairs.map(r=>r.kind))].map(k=>[k,{n:pairs.filter(r=>r.kind===k).length,excess:avg(pairs.filter(r=>r.kind===k).map(r=>r.y))}])),pair:compare(pairs),split1:compare(split(pairs,1),true),split2:compare(split(pairs,2),true),pairs}}
 let arms=[];for(let set of Object.keys(forestSets))for(let cut of [5,10])for(let broad of [false,true])arms.push(arm(set,cut,broad));
 let primary=arms[0],trim=a=>({n:a.n,pair:a.pair.matched.difference,split1:a.split1.matched.difference,split2:a.split2.matched.difference,focal:a.split1.matched.focal,controls:a.split1.matched.controls,heldForestPairs:a.split1.matched.heldForestPairs});
 let deletions={forest:primary.forests.map(f=>({omit:f,...trim(arm("all",5,false,null,f))})),taxon:primary.taxa.map(s=>({omit:s,...trim(arm("all",5,false,s,null))}))};
 return {sources:{inventory:"e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d",traits:"4918c802c8eced5472e6e6bf791ee597abd6973f"},inventory:{rows:acoustic.length,taxa:new Set(acoustic.map(r=>r.species)).size,forests:forestSets.all,overlapCapture:forestSets.all.filter(f=>capture.has(f))},coverage,arms,deletions};
}
if(require.main===module){const fs=require('fs');const [a,b]=process.argv.slice(2);console.log(JSON.stringify(analysis(fs.readFileSync(a,'utf8'),fs.readFileSync(b,'utf8')),null,2));}
module.exports=analysis;
