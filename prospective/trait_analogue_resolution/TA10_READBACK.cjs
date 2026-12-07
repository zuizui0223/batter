const fs=require('fs');
function audit(result,table,ledgers){
 const mean=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null, uniq=a=>[...new Set(a)],group=(a,f)=>{let m=new Map;for(const x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return [...m.values()]};
 let checks=0,error=0,rows=0;function eq(a,b){if(a===null&&b===null){checks++;return}if(!Number.isFinite(a)||!Number.isFinite(b))throw Error("nonfinite");checks++;error=Math.max(error,Math.abs(a-b));}
 const ms=["P","W","D","A","J","B","C"],keys=["sign","stable","stable_correct"],idx=new Map(table.rows.map(r=>[[r[0],r[1],r[2]].join("|"),r]));
 function obs(r,m,k){let y=r.y,p=r.pred[m],h=r.hull[m];if(k==="sign")return Math.abs(y)<1e-12||Math.abs(p)<1e-12?.5:+(Math.sign(y)===Math.sign(p));if(k==="stable")return +(h.lo>1e-12||h.hi< -1e-12);return +(h.lo>1e-12&&y>1e-12||h.hi< -1e-12&&y< -1e-12);}
 function avgPanel(rr,m,k){return mean(group(rr,r=>r.f).map(f=>mean(group(f,r=>r.c).map(c=>mean(c.map(r=>obs(r,m,k)))))));}
 for(let ld of ledgers){
   let v=result.result[ld.spec.id];if(!v)throw Error("missing spec "+ld.spec.id);
   for(let mode of ["strict","known"]){
     let rr=ld[mode],s=v[mode];rows+=rr.length;eq(rr.length,s.n);eq(rr.length+ld[mode+"_stops"].length,v.requested);
     for(let r of rr){
       let a=idx.get([r.a,r.f,r.c].join("|")),b=idx.get([r.b,r.f,r.c].join("|"));if(!a||!b)throw Error("missing observed row");
       eq(a[4],r.meanA);eq(b[4],r.meanB);eq(a[3],r.nA);eq(b[3],r.nB);eq(a[4]-b[4],r.y);eq(Math.sqrt(a[5]**2/a[3]+b[5]**2/b[3]),r.se);eq(+(Math.abs(r.y)>1.96*r.se),+r.strong);
       if(r.nA<ld.spec.cut||r.nB<ld.spec.cut||ld.spec.strong&&!r.strong)throw Error("cutoff");
       for(let m of ms){let h=r.hull[m];if(r.pred[m]<h.lo-1e-10||r.pred[m]>h.hi+1e-10)throw Error("hull");eq(h.stable,h.lo>1e-12?1:h.hi< -1e-12?-1:0);eq(+h.correct,obs(r,m,"stable_correct"))}
     }
     if(!rr.length)continue;
     eq(uniq(rr.map(r=>r.f)).length,s.forests);eq(uniq(rr.map(r=>r.f+"|"+r.c)).length,s.panels);eq(uniq(rr.map(r=>[r.a,r.b].sort().join("|"))).length,s.pairs);eq(uniq(rr.flatMap(r=>[r.a,r.b])).length,s.species);
     for(let k of keys)for(let m of ms){
       eq(avgPanel(rr,m,k),s[k][m]);eq(mean(group(rr,r=>[r.a,r.b].sort().join("|")).map(g=>mean(g.map(r=>obs(r,m,k))))),s[k+"_pair_equal"][m]);
       eq(mean(uniq(rr.flatMap(r=>[r.a,r.b])).map(t=>avgPanel(rr.filter(r=>r.a===t||r.b===t),m,k))),s[k+"_species_equal"][m]);
       for(let x of s.by_f)eq(avgPanel(rr.filter(r=>r.f===x.f),m,k),x[k][m]);
       for(let x of s.by_panel)eq(mean(rr.filter(r=>r.f+"|"+r.c===x.panel).map(r=>obs(r,m,k))),x[k][m]);
     }
     for(let k of keys)for(let [a,b] of [["W","B"],["A","C"],["W","D"],["A","J"]]){let g=s.gains[k+"_"+b+a];eq(s[k][b]-s[k][a],g.forest);eq(s[k+"_pair_equal"][b]-s[k+"_pair_equal"][a],g.pair);eq(s[k+"_species_equal"][b]-s[k+"_species_equal"][a],g.species);}
   }
 }
 if(error>1e-12)throw Error("audit "+error);return {checks,maxError:error,rows,scenarios:ledgers.map(l=>l.spec.id),note:"Stored numerical results only, not independent original source verification or model fit."};
}
const [r,t,o,...l]=process.argv.slice(2);const read=p=>JSON.parse(fs.readFileSync(p,'utf8'));fs.writeFileSync(o,JSON.stringify(audit(read(r),read(t),l.map(read)),null,2)+'\n',{flag:'wx'});
