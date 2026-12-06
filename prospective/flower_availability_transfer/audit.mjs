// Node.js: node audit.mjs <author source dir> <results dir>
import fs from 'node:fs';import path from 'node:path';
function independent(raw,outputs){
 const parse=s=>{const lines=s.trimEnd().split(/\r?\n/).map(l=>l.slice(1,-1).split('","').map(x=>x.replaceAll('""','"'))),h=lines.shift();return lines.map(l=>{if(l.length!==h.length)throw Error("CSV shape");return Object.fromEntries(h.map((k,i)=>[k,l[i]]))})};
 const names=["dry","dry-wet","wet","wet-dry"],mon=[["E","F","G"],["H","I","J"],["K","L","A"],["B","C","D"]],maps={bau:"BAU",hym:"HYM",pse:"PSE",car:"CAR",mer:"MER",mim:"MIM",psi:"PSI",lam:"LAM",hip:"HIP",laf:"LAF",jus:"JUS",ipo:"IPO",lue:"LUE"},np={bgoy:"BAU",bholo:"BAU",brufa:"BAU",bruf:"BAU",hstig:"HYM",hcou:"HYM",ptom:"PSE",plon:"PSE",cbra:"CAR",mtom:"MER",mset:"MIM",prob:"PSI",lter:"LAM",hglau:"HIP",lpac:"LAF",ipro:"IPO"};
 const groups=Object.values(maps),S=a=>a.reduce((u,v)=>u+v,0),U=a=>[...new Set(a)],key=(...x)=>x.join("|"),records=[],N={};
 const month=parse(outputs.month),avail=parse(outputs.availability),units=parse(outputs.unit),summary=parse(outputs.summary),fold=parse(outputs.fold),support=parse(outputs.support),orig=JSON.parse(outputs.result);
 const tests={source:0,availability:0,eligibility:0,score:0,aggregate:0};let max=0;
 const close=(k,x,y,label)=>{if(typeof y==="number"){const d=Math.abs(Number(x)-y);if(!Number.isFinite(d)||d>1e-10)throw Error(label+" "+x+" vs "+y);max=Math.max(max,d)}else if(String(x)!==String(y))throw Error(label+" "+x+" vs "+y);tests[k]++};
 for(let t=0;t<4;t++){const lines=raw[names[t]].trimEnd().split(/\r?\n/).map(x=>x.split("\t")),head=lines.shift();for(const r of lines){const bat=r[0];N[key(t,bat)]=S(r.slice(1).map(Number));for(let j=1;j<r.length;j++)records.push({t,bat,g:np[head[j].toLowerCase()]??"unmatched",y:+r[j]})}}
 const bats=U(records.map(x=>x.bat)),counts=(t,b,g)=>S(records.filter(x=>x.t===t&&x.bat===b&&x.g===g).map(x=>x.y));
 close("source",records.length,393,"network cells");close("source",S(records.map(r=>r.y)),orig.source.network_total,"network sum");close("source",S(records.filter(r=>r.g!=="unmatched").map(r=>r.y)),orig.source.matched_panel_total,"panel sum");
 for(const r of month)close("availability",r.group,maps[r.plant_code.slice(0,3).toLowerCase()],"plant code group");
 const A=(t,g)=>S(month.filter(r=>maps[r.plant_code.slice(0,3).toLowerCase()]===g&&mon[t].includes(r.month)).map(r=>+r.abundance));
 for(const r of avail)close("availability",r.flowering_individual_count_sum,A(names.indexOf(r.season),r.group),"season counts");
 const unitKey=x=>key(x.panel,+x.alpha,x.season,x.bat),uMap=new Map(units.map(x=>[unitKey(x),x]));const models=["U","A","S","P","SA","PA"];
 for(const row of support){const t=names.indexOf(row.season),b=row.bat,a=+row.alpha,G=row.panel==="full_13"?groups:groups.filter(g=>!["MER","MIM","HIP","IPO","JUS","LUE"].includes(g));
  const f=(t,g)=>(A(t,g)+a)/S(G.map(j=>A(t,j)+a));
  const y=G.map(g=>counts(t,b,g)),n=S(y);
  const tr=[0,1,2,3].filter(v=>v!==t);
  const gen=bb=>{const v=G.map(g=>S(tr.flatMap(t=>bb.map(b=>counts(t,b,g)))));const n=S(v);return {v,n,expo:G.map(g=>S(tr.map(t=>f(t,g)*S(G.flatMap(j=>bb.map(b=>counts(t,b,j)))))))}};
  const v=gen([b]),o=gen(bats.filter(x=>x!==b)),ok=n>0&&v.n>0&&o.n>0;
  for(const [k,w] of [["held_count",n],["focal_train_count",v.n],["other_train_count",o.n],["eligible",String(ok)],["eligible_min3",String(ok&&n>=3&&v.n>=3)]])close("eligibility",row[k],w,k);
  if(!ok){if(uMap.has(unitKey(row)))throw Error("excluded unit score");continue}
  const u=uMap.get(unitKey(row));if(!u)throw Error("missing scored unit");
  const weights={U:G.map(()=>1),A:G.map(g=>f(t,g)),S:v.v.map(x=>x+a),P:o.v.map(x=>x+a),SA:G.map((g,i)=>(v.v[i]+a)*f(t,g)/v.expo[i]),PA:G.map((g,i)=>(o.v[i]+a)*f(t,g)/o.expo[i])};
  for(const m of models){const w=weights[m],Z=S(w),ce=Math.log(Z)-S(w.map((x,i)=>y[i]*Math.log(x)))/n,h=1-S(w.map((x,i)=>Math.sqrt(x/Z*y[i]/n)));
   close("score",u[m+"_CE"],ce,"unit CE "+m);close("score",u[m+"_H2"],h,"unit H2 "+m)}
 }
 const comparisons=[["S","SA"],["P","PA"],["PA","SA"],["A","SA"],["P","S"]];
 for(const r of [...summary,...fold]){const rows=units.filter(x=>x.panel===r.panel&&+x.alpha===+r.alpha&&(r.subset==="all"||x.eligible_min3==="true")&&(!r.omitted||x.season!==r.omitted)&&(!r.season||x.season===r.season));close("aggregate",r.bat_season_rows,rows.length,"unit support");if(!rows.length)continue;const seasons=U(rows.map(x=>x.season));const mean=xs=>S(xs)/xs.length;const agg=f=>r.weighting==="count_weighted"?S(rows.map(x=>+x.held_count*f(x)))/S(rows.map(x=>+x.held_count)):mean(seasons.map(t=>mean(rows.filter(x=>x.season===t).map(f))));
  for(const m of models)for(const score of ["CE","H2"])close("aggregate",r[m+"_"+score],agg(x=>+x[m+"_"+score]),m+"_"+score);
  for(const [a,b] of comparisons)for(const score of ["CE","H2"])close("aggregate",r[a+"_minus_"+b+"_"+score],agg(x=>+x[a+"_"+score]-+x[b+"_"+score]),"gain");
 }
 const primaryRows=units.filter(x=>x.panel==="full_13"&&+x.alpha===.5);
 let zeroCount=0,zeroCells=0;for(const x of primaryRows){const t=names.indexOf(x.season);for(const g of groups){const n=counts(t,x.bat,g);if(n>0&&A(t,g)===0){zeroCount+=n;zeroCells++}}}
 const sensitivity=fold.filter(x=>+x.alpha===.5).map(x=>({panel:x.panel,subset:x.subset,season:x.season,n:+x.bat_season_rows,gain:+x.S_minus_SA_CE,speciesGain:+x.PA_minus_SA_CE,availabilityShared:+x.P_minus_PA_CE}));
 return {status:"PASS",tests,total:S(Object.values(tests)),maximum_numeric_difference:max,source_network_cells:records.length,primary_eligible_zero_flowering_positive_cells:zeroCells,primary_eligible_zero_flowering_positive_links:zeroCount,primary_eligible_held_links:S(primaryRows.map(x=>+x.held_count)),sensitivity,plant_codes:U(month.map(x=>x.plant_code)).sort(),limits:"Independent multinomial score reconstruction from original text matrices and CRC-verified workbook-derived month table; no independent raw workbook parser or separate field campaign."}
}
const [root,out]=process.argv.slice(2);if(!root||!out)throw Error('input/output dirs required');const raw={};for(const n of ['dry','dry-wet','wet','wet-dry'])raw[n]=fs.readFileSync(path.join(root,n+'.txt'),'utf8');const files={"month":"month_availability.csv","availability":"season_availability.csv","unit":"unit_scores.csv","summary":"summary.csv","fold":"fold_scores.csv","support":"support.csv","result":"result.json"};const outputs=Object.fromEntries(Object.entries(files).map(([k,p])=>[k,fs.readFileSync(path.join(out,p),'utf8')]));console.log(JSON.stringify(independent(raw,outputs),null,2));
