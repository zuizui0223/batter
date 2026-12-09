// node habitat_context.cjs field_inventory.csv silva2020_table1.csv RESULT.json
function habitatContext(raw, silva, amana) {
 const parse=s=>{let [h,...a]=s.trim().split(/\r?\n/).map(l=>l.split(","));return a.map(r=>{if(r.length!==h.length)throw Error("csv width");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})};
 const C=["platyrrhinus_helleri","vampyriscus_brocki","uroderma_bilobatum","artibeus_planirostris","artibeus_lituratus","artibeus_obscurus"],U=["rhinophylla_pumilio","carollia_castanea","sturnira_tildae","carollia_perspicillata"],guild=Object.fromEntries([...C.map(s=>[s,"C"]),...U.map(s=>[s,"U"])]), avg=x=>x.length?x.reduce((a,b)=>a+b,0)/x.length:null;
 const a=parse(raw).filter(r=>r.forest==="Pinkaiti"&&r.method==="capture"&&guild[r.species]), b=parse(silva), sum=(r,keys)=>keys.reduce((s,k)=>s+Number(r[k]),0), cf=["cf_u","cf_lm","cf_um","cf_sc"],fr=["f_u","f_lm","f_um","f_sc"];
 for(const x of a)if(+x.records!==+x.low+ +x.high||!(+x.effort_ratio>0))throw Error("Pinkaiti counts");
 const inconsistent=b.filter(r=>sum(r,cf)!==+r.cf_total||sum(r,fr)!==+r.f_total).map(r=>r.species);
 let pink=[];for(let s of [...C,...U]){let u=a.filter(r=>r.species===s&&r.condition==="unlogged"),l=a.filter(r=>r.species===s&&r.condition==="logged");if(u.length>1||l.length>1)throw Error("duplicate");if(u.length===1&&l.length===1)pink.push({s,g:guild[s],ref:[+u[0].low,+u[0].high],dist:[+l[0].low,+l[0].high]})}
 function bdffp(upper){return b.filter(r=>guild[r.species]&&!inconsistent.includes(r.species)).map(r=>({s:r.species,g:guild[r.species],ref:[+r.cf_u,sum(r,upper.map(k=>"cf_"+k))],dist:[+r.f_u,sum(r,upper.map(k=>"f_"+k))]}))}
 const y=(c,h=.5)=>Math.log((c[1]+h)/(c[0]+h));
 const estim=(rows,h=.5,genus=false)=>{
   let group=g=>{let z=rows.filter(r=>r.g===g);if(!z.length)return null;let z2=genus?Object.values(Object.groupBy(z,r=>r.s.split("_")[0])).map(k=>({refY:avg(k.map(r=>r.refY)),distY:avg(k.map(r=>r.distY))})):z;return {n:z.length,genera:new Set(z.map(r=>r.s.split("_")[0])).size,ref:avg(z2.map(r=>r.refY)),dist:avg(z2.map(r=>r.distY))}};
   const z=rows.map(r=>({...r,refY:y(r.ref,h),distY:y(r.dist,h),shift:y(r.dist,h)-y(r.ref,h)}));let c=groupZ("C"),u=groupZ("U");function groupZ(g){let k=z.filter(r=>r.g===g);if(!k.length)return null;let v=genus?Object.values(Object.groupBy(k,r=>r.s.split("_")[0])).map(q=>({refY:avg(q.map(r=>r.refY)),distY:avg(q.map(r=>r.distY))})):k;return {n:k.length,genera:new Set(k.map(r=>r.s.split("_")[0])).size,ref:avg(v.map(r=>r.refY)),dist:avg(v.map(r=>r.distY))}};
   if(!c||!u)return null;let ref=c.ref-u.ref,dist=c.dist-u.dist;return {C:c,U:u,refGap:ref,distGap:dist,delta:dist-ref,absDelta:Math.abs(dist)-Math.abs(ref),refOR:Math.exp(ref),distOR:Math.exp(dist),orderMaintained:ref*dist>0,rows:z}
 };
 const select=(rows,n)=>rows.filter(r=>r.ref[0]+r.ref[1]>=n&&r.dist[0]+r.dist[1]>=n);
 function summary(rows,n){let d=select(rows,n),m=estim(d);let pairs=d.filter(r=>r.g==="C").flatMap(r=>d.filter(t=>t.g==="U").map(t=>{let z=estim([r,t]);return {C:r.s,U:t.s,refGap:z.refGap,distGap:z.distGap,delta:z.delta,absDelta:z.absDelta,orderMaintained:z.orderMaintained}}));return {n,eligible:d.length,main:m,genus:estim(d,.5,true),pseudo:[.25,1].map(h=>({h,estimate:estim(d,h)})),pairs,loo:d.map(r=>({omit:r.s,result:estim(d.filter(t=>t.s!==r.s))})),fixed:estim(d.filter(r=>["artibeus_planirostris","carollia_perspicillata"].includes(r.s)))}} 
 let sets={pinkaiti:pink,bdffp_upper:bdffp(["lm","um","sc"]),bdffp_subcanopy:bdffp(["sc"])};
 let arms=Object.fromEntries(Object.entries(sets).map(([k,v])=>[k,[5,1,10].map(n=>summary(v,n))]));
 let common=select(pink,5).map(r=>r.s).filter(s=>select(sets.bdffp_upper,5).some(r=>r.s===s));
 let a0=amana.same_pair[0], am=amana.same_pair.slice(1).map(q=>({habitat:q.habitat,...estim([{s:"artibeus_planirostris",g:"C",ref:[a0.lowerC,a0.upperC],dist:[q.lowerC,q.upperC]},{s:"carollia_perspicillata",g:"U",ref:[a0.lowerU,a0.upperU],dist:[q.lowerU,q.upperU]}])}));
 return {sources:{pink:"e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d",bdffp:"1cba7712b62498f22224387cc2a187feda1263c4",amana:"e07e78b212b43b39031c47dc8ccffc15a0bbaa83"},audit:{pinkRows:a.length,silvaRows:b.length,inconsistent,silvaTotals:Object.fromEntries([...cf,"cf_total",...fr,"f_total"].map(k=>[k,sum(Object.fromEntries([]),[])+b.reduce((v,r)=>v+ +r[k],0)])),primaryFlood:"SUPPORT_STOP"},arms,common:{species:common,pink:estim(pink.filter(r=>common.includes(r.s))),bdffp:estim(sets.bdffp_upper.filter(r=>common.includes(r.s)))},amanaFixed:am};
}
if(require.main===module){const fs=require('fs');const [a,b,c]=process.argv.slice(2);console.log(JSON.stringify(habitatContext(fs.readFileSync(a,'utf8'),fs.readFileSync(b,'utf8'),JSON.parse(fs.readFileSync(c,'utf8'))),null,2));}
module.exports=habitatContext;
