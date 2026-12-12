function analyze(targetText,fitText,resultText,fieldText,foodText){
 const rows=JSON.parse(targetText),fits=JSON.parse(fitText),prior=JSON.parse(resultText),food=JSON.parse(foodText);
 const sum=a=>a.reduce((s,x)=>s+x,0),avg=a=>a.length?sum(a)/a.length:null,uniq=a=>[...new Set(a)],gen=s=>s.split("_")[0];let checks=0,maxError=0;
 function ck(a,b,tol=1e-8){if(a===null&&b===null)return;let e=Math.abs(a-b);if(a===null||b===null||!Number.isFinite(e)||e>tol)throw Error("mismatch "+a+" "+b);checks++;maxError=Math.max(maxError,e)}
 function csv(s){let rows=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else v+=c}else if(c==='"')q=true;else if(c===","){r.push(v);v=""}else if(c==="\n"){r.push(v.replace(/\r$/,""));if(r.some(x=>x.trim()))rows.push(r);r=[];v=""}else v+=c}if(v||r.length){r.push(v);if(r.some(x=>x.trim()))rows.push(r)}let h=rows.shift();if(q||rows.some(x=>x.length!==h.length))throw Error("csv");return rows.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))}
 const field=csv(fieldText).filter(r=>r.method==="capture"&&r.forest!=="PedrasGrandes"),fm=new Map(field.map(r=>[[r.forest,r.condition,r.species].join("|"),r]));if(fm.size!==field.length)throw Error("duplicate field");
 const fMap=new Map(fits.map(f=>[[f.arm,f.layer,f.held,f.model].join("|"),f]));if(fMap.size!==fits.length)throw Error("duplicate fits");
 const softmax=a=>{let m=Math.max(...a),z=a.map(x=>Math.exp(x-m)),s=sum(z);return z.map(x=>x/s)};
 function ce(y,p){return -sum(y.map((v,i)=>v*Math.log(p[i])))}
 function aggregate(rr,keys){let fs=uniq(rr.map(r=>r.forest));function get(r){return uniq(r.map(x=>x.forest)).map(f=>({forest:f,...Object.fromEntries(keys.map(k=>[k,avg(r.filter(x=>x.forest===f).map(x=>x[k]))]))}))}let by=get(rr),means=Object.fromEntries(keys.map(k=>[k,avg(by.map(x=>x[k]))]));return {rows:rr.length,forests:fs.length,means,by,wins:Object.fromEntries(keys.map(k=>[k,by.filter(r=>r[k]>1e-12).length])),deleteRange:Object.fromEntries(keys.map(k=>{let d=fs.map(f=>avg(get(rr.filter(r=>r.forest!==f)).map(x=>x[k]))).filter(x=>x!==null);return [k,d.length?[Math.min(...d),Math.max(...d)]:null]}))}}
 let panels=[],gledger=[];
 for(const r of rows){
   let source=r.sp.map(s=>fm.get(r.panel+"|"+s));if(source.some(x=>!x))throw Error("missing source");
   let counts=source.map(x=>{let l=+x.low,h=+x.high,n=+x.records;if(!Number.isInteger(l)||!Number.isInteger(h)||l<0||h<0||n!==l+h||n<5)throw Error("count");return r.layer==="U"?h:l});
   let n=sum(counts);if(n<=0)throw Error("zero layer");
   for(let i=0;i<r.sp.length;i++)ck(counts[i]/n,r.y[i]);
   for(const m of ["G","S"]){let f=fMap.get([r.arm,r.layer,r.targetForest,m].join("|"));if(!f||f.trainForests.includes(r.targetForest))throw Error("fit unavailable/leak");let b=new Map(f.terms.map((x,i)=>[x,f.b[i]])),p=softmax(r.sp.map(s=>b.get(m==="G"?"g:"+gen(s):"s:"+s)||0));for(let i=0;i<p.length;i++)ck(p[i],r.pred[m].p[i]);}
   let gs=uniq(r.sp.map(gen)),decomp={};for(const m of Object.keys(r.pred)){
     const p=r.pred[m].p;let groups=gs.map(g=>{let ids=r.sp.map((s,i)=>gen(s)===g?i:-1).filter(i=>i>=0),Y=sum(ids.map(i=>r.y[i])),P=sum(ids.map(i=>p[i])),between=-Y*Math.log(P),within=Y>0?-sum(ids.map(i=>r.y[i]*Math.log(p[i]/P))):0;
       if(m==="G")for(let i of ids)ck(p[i]/P,1/ids.length);
       return {g,sp:ids.map(i=>r.sp[i]),Y,P,n:ids.length,count:sum(ids.map(i=>counts[i])),between,within,condCE:Y>0?within/Y:null};
     });let between=sum(groups.map(x=>x.between)),within=sum(groups.map(x=>x.within));ck(between+within,r.loss[m].ce);ck(ce(r.y,p),r.loss[m].ce);decomp[m]={between,within,total:between+within,groups};
   }
   let comps=[["N","G"],["G","S"],...(r.arm==="primary"?[["G","GD"],["S","SGD"]]:[["S","SG"]])],contrasts={};for(let [a,b] of comps){let x=decomp[a],y=decomp[b];let g=x.groups.map((v,i)=>{let w=y.groups[i];return {g:v.g,sp:v.sp,Y:v.Y,n:v.n,count:v.count,between:v.between-w.between,within:v.within-w.within,conditional:v.Y>0?(v.within-w.within)/v.Y:null}});let between=sum(g.map(x=>x.between)),within=sum(g.map(x=>x.within)),total=between+within;ck(total,r.loss[a].ce-r.loss[b].ce);contrasts[a+"_"+b]={between,within,total,groups:g};}
   let gr=contrasts.G_S.groups;panels.push({arm:r.arm,layer:r.layer,panel:r.panel,forest:r.targetForest,sp:r.sp,totalCount:n,multiGenusMass:sum(gr.filter(g=>g.n>=2).map(g=>g.Y)),multiGenusCount:sum(gr.filter(g=>g.n>=2).map(g=>g.count)),multiGenusPositive:gr.filter(g=>g.n>=2&&g.Y>0).length,contrasts});
   for(let g of gr)gledger.push({arm:r.arm,layer:r.layer,panel:r.panel,forest:r.targetForest,...g});
 }
 let arms=[];
 for(const arm of uniq(panels.map(r=>r.arm))){
   let z=panels.filter(r=>r.arm===arm),byLayer={},contrasts=Object.keys(z[0].contrasts);
   for(const h of ["U","L"]){let r=z.filter(x=>x.layer===h);let s={};for(const k of contrasts){let v=aggregate(r.map(x=>({forest:x.forest,...x.contrasts[k]})),["between","within","total"]);let [a,b]=k.split("_"),p=prior.arms.find(q=>q.name===arm).stats[h].composition.means;ck(v.means.total,p[a+"_ce"]-p[b+"_ce"]);s[k]=v;}
     byLayer[h]={comparisons:s,support:aggregate(r,["multiGenusMass","multiGenusCount","multiGenusPositive"]),counts:sum(r.map(x=>x.totalCount)),genera:uniq(r.flatMap(x=>x.contrasts.G_S.groups.filter(g=>g.n>=2&&g.Y>0).map(g=>g.g))).sort()};
   }
   let pairPanels=[],matched=[],unmatched=[];
   for(const u of z.filter(r=>r.layer==="U")){
     let l=z.find(r=>r.layer==="L"&&r.panel===u.panel);if(!l||JSON.stringify(l.sp)!==JSON.stringify(u.sp))throw Error("roster mismatch");
     let gs=u.contrasts.G_S.groups,ls=l.contrasts.G_S.groups;
     let mass=0,skill=0,other=0,matchU=0,matchL=0;
     for(let i=0;i<gs.length;i++){
       let a=gs[i],b=ls[i];if(a.g!==b.g||a.n!==b.n)throw Error("genus mismatch");if(a.n<2){ck(a.within,0);ck(b.within,0);continue;}
       if(a.Y>0&&b.Y>0){let M=(a.conditional+b.conditional)/2*(b.Y-a.Y),K=(a.Y+b.Y)/2*(b.conditional-a.conditional);ck(M+K,b.within-a.within);mass+=M;skill+=K;matchU+=a.Y;matchL+=b.Y;matched.push({arm,panel:u.panel,forest:u.forest,g:a.g,sp:a.sp,Y_U:a.Y,Y_L:b.Y,count_U:a.count,count_L:b.count,U:a.conditional,L:b.conditional,diff:b.conditional-a.conditional,mass:M,skill:K})}
       else {other+=b.within-a.within;unmatched.push({panel:u.panel,forest:u.forest,g:a.g,Y_U:a.Y,Y_L:b.Y,contribution:b.within-a.within})}
     }
     let U=u.contrasts.G_S,L=l.contrasts.G_S;
     ck(mass+skill+other,L.within-U.within);
     pairPanels.push({forest:u.forest,panel:u.panel,total:L.total-U.total,between:L.between-U.between,within:L.within-U.within,mass,skill,unmatched:other,matchU,matchL});
   }
   // Equal genus within panel, then equal panels within forest, to separate abundance weighting.
   let equalGroups=uniq(matched.map(r=>r.panel)).map(k=>{let a=matched.filter(r=>r.panel===k);return {forest:a[0].forest,panel:k,U:avg(a.map(r=>r.U)),L:avg(a.map(r=>r.L)),diff:avg(a.map(r=>r.diff))}});
   let pair=aggregate(pairPanels,["total","between","within","mass","skill","unmatched","matchU","matchL"]),eg=aggregate(equalGroups,["U","L","diff"]);
   let genus=uniq(matched.map(r=>r.g)).map(g=>{let a=matched.filter(r=>r.g===g);return {g,rows:a.length,forests:uniq(a.map(r=>r.forest)).length,species:uniq(a.flatMap(r=>r.sp)),...aggregate(a,["U","L","diff","mass","skill"])}});
   arms.push({arm,byLayer,pair,equalGroups:eg,matchedRows:matched.length,matchedGenera:genus,unmatched,matched});
 }
 const foodArms=food.filter(a=>a.settings.roster==="fruit"&&a.settings.mode==="full");const fruit=new Set(foodArms.flatMap(a=>a.profiles.map(p=>p.species)));
 let foodAudit=[];
 for(const arm of arms)for(const f of foodArms)for(const cutoff of [5,10]){
   let prof=new Map(f.profiles.map(p=>[p.forest+"|"+p.species,p]));if(prof.size!==f.profiles.length)throw Error("dup profile");
   let pairs=[];
   for(const p of panels.filter(p=>p.arm===arm.arm&&p.layer==="U")){let lp=panels.find(r=>r.arm===p.arm&&r.layer==="L"&&r.panel===p.panel);for(const g of p.contrasts.G_S.groups){if(g.n<2)continue;let gg=lp.contrasts.G_S.groups.find(x=>x.g===g.g);let sp=g.sp.filter(s=>fruit.has(s)&&+fm.get(p.panel+"|"+s).records>=cutoff);for(let i=0;i<sp.length;i++)for(let j=i+1;j<sp.length;j++){
     const a=sp[i],b=sp[j],x=prof.get(p.forest+"|"+a),y=prof.get(p.forest+"|"+b),eligible=!!(x?.eligible&&y?.eligible),positive=g.Y>0&&gg.Y>0;
     let rec={panel:p.panel,forest:p.forest,genus:g.g,pair:[a,b].sort().join("|"),a,b,eligible,positive,profileA:x?{eligible:x.eligible,nStudies:x.studies.length,nPlants:x.plants.length}:null,profileB:y?{eligible:y.eligible,nStudies:y.studies.length,nPlants:y.plants.length}:null};
     if(eligible){let A=new Set(x.plants),B=new Set(y.plants),shared=[...A].filter(v=>B.has(v)).sort(),onlyA=[...A].filter(v=>!B.has(v)).sort(),onlyB=[...B].filter(v=>!A.has(v)).sort();rec.food={shared,onlyA,onlyB,jaccard:1-shared.length/(shared.length+onlyA.length+onlyB.length),scoreDifference:x.score-y.score};}
     pairs.push(rec);
   }}}
   let admitted=pairs.filter(p=>p.eligible&&p.positive),groups=uniq(admitted.map(p=>p.genus)).map(g=>({genus:g,rows:admitted.filter(p=>p.genus===g).length,pairs:uniq(admitted.filter(p=>p.genus===g).map(p=>p.pair)).length}));
   let nForests=uniq(admitted.map(p=>p.forest)).length,nPairs=uniq(admitted.map(p=>p.pair)).length,coverage=pairs.length?admitted.length/pairs.length:null;
   foodAudit.push({arm:arm.arm,settings:f.settings,cutoff,eligibleRows:pairs.length,admittedRows:admitted.length,coverage,nForests,nPairs,groups,gate:nForests>=5&&nPairs>=10&&groups.filter(g=>g.pairs>=2).length>=3&&coverage>=.7,rows:pairs});
 }
 return {checks,maxError,arms,foodAudit,panels,gledger,notes:"Food lists are pre-survey four-genus plant occurrence lists, not local food density or vertical position. No food model fitted."};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(analyze(...process.argv.slice(2).map(x=>fs.readFileSync(x,'utf8')))));}
module.exports=analyze;
