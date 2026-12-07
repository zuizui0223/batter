const fs=require('fs');
function audit(result,old,novel,match,prior){
const mean=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null,unique=a=>[...new Set(a)],group=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return [...m.values()]};
const models=["P","W","D","A","J","B","C"],cs=[["BW","W","B"],["CA","A","C"],["DW","W","D"],["JA","A","J"]],ks=["gap","age","FLgap","coarse",...models.flatMap(m=>["sign_"+m,"mae_"+m]),...cs.flatMap(([c])=>["sign_"+c,"mae_"+c])];let checks=0,maxError=0;
function eq(x,y){if(x===null&&y===null){checks++;return}if(!Number.isFinite(x)||!Number.isFinite(y))throw Error("nonfinite");checks++;maxError=Math.max(maxError,Math.abs(x-y));}
const rowkey=r=>[r.f,r.c,r.a,r.b].join("|"),pair=r=>[r.a,r.b].sort().join("|"),gen=s=>s.split("_")[0],anns=new Map(result.source.strategy_taxa.map(x=>[x.species,x]));
function metrics(r){let x={gap:Math.abs(r.y),age:r.age,FLgap:r.FLgap,coarse:r.coarse};for(let m of models){x["sign_"+m]=Math.abs(r.y)<1e-12||Math.abs(r.pred[m])<1e-12?.5:+(Math.sign(r.y)===Math.sign(r.pred[m]));x["mae_"+m]=Math.abs(r.y-r.pred[m]);}for(let [k,a,b] of cs){x["sign_"+k]=x["sign_"+b]-x["sign_"+a];x["mae_"+k]=x["mae_"+a]-x["mae_"+b];}return x;}
function aggregate(rs,k){let fs=group(rs,r=>r.f);return mean(fs.map(f=>mean(group(f,r=>r.c).map(c=>mean(c.map(r=>r.metric[k]))))));}
let [h,...pr]=prior.trim().split(/\r?\n/).map(x=>x.split(","));let pp=new Map(pr.map(x=>{let r=Object.fromEntries(h.map((k,i)=>[k,x[i]]));return [[r.forest,r.condition,r.a,r.b].join("|"),r]}));let ageError=0,flError=0,coarseError=0;
for(let [panel,all] of [["old",old],["new",novel]]){
 let lookup=new Map(all.flatMap(r=>[[rowkey(r),r],[rowkey({...r,a:r.b,b:r.a}),r]]));
 for(let r of all){
   let m=metrics(r);for(let k of ks)eq(m[k],r.metric[k]);
   let a=anns.get(r.a),b=anns.get(r.b);eq(+r.valid,+(a.valid&&b.valid));if(r.valid){let s=a.entry,t=b.entry;let match=s.foraging_stratum===t.foraging_stratum,food=["dphy_plant","dphy_vertebrate","dphy_invertebrate"].every(k=>+s[k]===+t[k]);let c=match?(food?"exact":"same_substrate"):"different_substrate";if(c!==r.category)throw Error("category");eq(+r.split,+(s.split_source==="True"||t.split_source==="True"));}checks++;
   if(panel==="old"){let p=pp.get(rowkey(r));if(!p)throw Error("old TA1 key");ageError=Math.max(ageError,Math.abs(r.age-Number(p.age)));flError=Math.max(flError,Math.abs(r.FLgap-Number(p.FLgap)));coarseError=Math.max(coarseError,Math.abs(r.coarse-Number(p.coarse)));}
 }
 for(let [id,g] of [["primary",all.filter(r=>r.valid&&!r.split)],["include_split",all.filter(r=>r.valid)],["records10",all.filter(r=>r.valid&&!r.split&&r.nA>=10&&r.nB>=10)]]){
   for(let [cat,rs] of [["exact",g.filter(r=>r.category==="exact")],["same_substrate_different_diet",g.filter(r=>r.category==="same_substrate")],["different_substrate",g.filter(r=>r.category==="different_substrate")],["nonexact",g.filter(r=>r.category!=="exact")],["same_substrate_total",g.filter(r=>r.category!=="different_substrate")],["all",g]]){
     let s=result.result[panel].scenarios[id][cat];eq(rs.length,s.rows);eq(unique(rs.map(r=>pair(r))).length,s.pairs);eq(unique(rs.map(r=>r.f)).length,s.forests);eq(unique(rs.flatMap(r=>[r.a,r.b])).length,s.species);
     if(!rs.length)continue;
     const orient=panel==="old"?rs.flatMap(r=>[r,{...r,a:r.b,b:r.a}]):rs;
     let species=group(orient,r=>r.a),genera=group(species,x=>gen(x[0].a));
     for(let k of ks){eq(aggregate(rs,k),s.forest[k]);eq(mean(group(rs,pair).map(h=>mean(h.map(r=>r.metric[k])))),s.pair_equal[k]);eq(mean(species.map(h=>aggregate(h,k))),s.focal_equal[k]);eq(mean(genera.map(h=>mean(h.map(rr=>aggregate(rr,k))))),s.genus_equal[k]);}
   }
 }
 for(let [mode,ls] of Object.entries(match[panel])){
   let s=result.matched[panel][mode];eq(ls.length,s.support.n);
   for(let r of ls){let h=lookup.get(rowkey({f:r.f,c:r.c,a:r.focal,b:r.exact_partner})),l=lookup.get(rowkey({f:r.f,c:r.c,a:r.focal,b:r.other_partner}));if(!h||!l||h.category!=="exact"||l.category==="exact"||(mode==="same_substrate"&&l.category!=="same_substrate")||h.split||l.split||!h.valid||!l.valid||h.same_genus!==l.same_genus||h.same_family!==l.same_family||Math.abs(Math.log1p(h.age)-Math.log1p(l.age))>Math.log(1.5)+1e-12||Math.abs(h.FLgap-l.FLgap)>.15+1e-12||Math.abs(h.coarse-l.coarse)>.25+1e-12)throw Error("matched admission");checks++;for(let k of ks){eq(r.exact[k],h.metric[k]);eq(r.other[k],l.metric[k]);eq(r.metric[k],h.metric[k]-l.metric[k]);}}
   if(!ls.length)continue;
   for(let k of ks){let calc=(f)=>mean(group(ls,r=>r.f).map(ff=>mean(group(ff,r=>r.c).map(cc=>mean(group(cc,r=>r.focal).map(gg=>mean(gg.map(f))))))));eq(calc(r=>r.metric[k]),s.diff[k]);eq(calc(r=>r.exact[k]),s.means.exact[k]);eq(calc(r=>r.other[k]),s.means.other[k]);}
 }
}
if(maxError>1e-11||ageError>1e-9||flError>1e-9||coarseError>1e-9)throw Error("audit discrepancy "+JSON.stringify({maxError,ageError,flError,coarseError}));
return {checks,maxError,ageError,flError,coarseError,rows:old.length+novel.length,matched_rows:Object.values(match).flatMap(x=>Object.values(x)).reduce((s,x)=>s+x.length,0)};
}
const [a,b,c,d,e,out]=process.argv.slice(2);fs.writeFileSync(out,JSON.stringify(audit(...[a,b,c,d].map(p=>JSON.parse(fs.readFileSync(p))),fs.readFileSync(e,'utf8')),null,2)+'\n',{flag:'wx'});
