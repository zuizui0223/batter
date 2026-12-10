function analyze(traitText,fieldText){
 const avg=x=>x.length?x.reduce((a,b)=>a+b,0)/x.length:null,uniq=x=>[...new Set(x)],gen=x=>x.split("_")[0],pair=(a,b)=>[a,b].sort().join("|"),quant=(x,p)=>{let z=x.slice().sort((a,b)=>a-b),i=p*(z.length-1),k=Math.floor(i);return z[k]+(i-k)*(z[Math.min(k+1,z.length-1)]-z[k]);};
 function csv(s){let rows=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else v+=c}else if(c==='"')q=true;else if(c===","){r.push(v);v=""}else if(c==="\n"){r.push(v.replace(/\r$/,""));if(r.some(x=>x.trim()))rows.push(r);r=[];v=""}else v+=c}if(v||r.length){r.push(v);if(r.some(x=>x.trim()))rows.push(r)}let h=rows.shift();if(q||rows.some(x=>x.length!==h.length))throw Error("csv");return rows.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))}
 const t=JSON.parse(traitText).source.roster.map(r=>{if(![r.FL,r.LD3,r.LD5,r.AR,r.PF].every(x=>Number.isFinite(x)&&x>0))throw Error("trait values");return {species:r.species,vouchers:r.vouchers,x:[Math.log(r.LD3/r.FL),Math.log(r.LD5/r.FL),Math.log(r.PF),Math.log(r.AR)]}});
 if(t.length!==36||uniq(t.map(r=>r.species)).length!==36)throw Error("trait roster");
 const scale=[0,1,2,3].map(j=>{let x=t.map(r=>r.x[j]),m=avg(x);return Math.sqrt(avg(x.map(v=>(v-m)**2)))});
 const lookup=new Map(t.map(r=>[r.species,r])),traits=new Map;
 for(let i=0;i<t.length;i++)for(let j=i+1;j<t.length;j++){let a=t[i],b=t[j],d=a.x.map((x,k)=>(x-b.x[k])/scale[k]);traits.set(pair(a.species,b.species),{D:Math.hypot(d[0],d[1])/Math.sqrt(2),A:Math.abs(d[2]),AR:Math.abs(d[3]),minVouchers:Math.min(a.vouchers,b.vouchers),sameGenus:gen(a.species)===gen(b.species)})}
 const values=[...traits.values()],thresholds=Object.fromEntries(["D","A","AR"].map(k=>[k,{median:quant(values.map(r=>r[k]),.5),Q75:quant(values.map(r=>r[k]),.75)}]));
 for(const v of values){v.group=(v.D>thresholds.D.median?"H":"L")+(v.A>thresholds.A.median?"H":"L");v.extreme=v.D>thresholds.D.Q75&&v.A>thresholds.A.Q75;v.groupAR=(v.AR>thresholds.AR.median?"H":"L")+(v.A>thresholds.A.median?"H":"L")}
 const raw=csv(fieldText),field=raw.filter(r=>lookup.has(r.species)&&r.forest!=="PedrasGrandes"&&+r.records>=5&&["capture","acoustic"].includes(r.method));let panels=new Map;
 for(let r of field){let k=[r.method,r.forest,r.condition].join("|");if(!panels.has(k))panels.set(k,[]);let lo=+r.low,hi=+r.high,n=+r.records,e=+r.effort_ratio;if(!Number.isInteger(lo)||!Number.isInteger(hi)||lo<0||hi<0||lo+hi!==n||!(e>0))throw Error("counts");panels.get(k).push({species:r.species,lo,hi,n,e})}
 let audit={panels:panels.size,tailChecks:0,maxTailError:0,maxNormalization:0,conditionRows:0,degenerate:0};
 const lf=[0];function lc(n,k){if(k<0||k>n)return -Infinity;while(lf.length<=n)lf.push(lf[lf.length-1]+Math.log(lf.length));return lf[n]-lf[k]-lf[n-k]}
 function dist(n,m,U,x,th){
   let l=Math.max(0,U-m),h=Math.min(n,U);if(x<l||x>h)throw Error("outside support");
   const z=Array.from({length:h-l+1},(_,i)=>lc(n,l+i)+lc(m,U-l-i)+th*(l+i)),mx=Math.max(...z),w=z.map(v=>Math.exp(v-mx)),s=w.reduce((a,b)=>a+b,0);
   const low=w.slice(0,x-l+1).reduce((a,b)=>a+b,0)/s,up=w.slice(x-l).reduce((a,b)=>a+b,0)/s;
   // independent ratio recurrence initialized to arbitrary log weight zero, reversed calculation
   const r=[0];for(let k=h;k>l;k--){r.push(r[r.length-1]+Math.log(k)+Math.log(m-U+k)-Math.log(n-k+1)-Math.log(U-k+1)-th)}r.reverse();
   const mx2=Math.max(...r),ww=r.map(v=>Math.exp(v-mx2)),ss=ww.reduce((a,b)=>a+b,0),lo2=ww.slice(0,x-l+1).reduce((a,b)=>a+b,0)/ss,up2=ww.slice(x-l).reduce((a,b)=>a+b,0)/ss;
   audit.tailChecks+=2;audit.maxTailError=Math.max(audit.maxTailError,Math.abs(low-lo2),Math.abs(up-up2));audit.maxNormalization=Math.max(audit.maxNormalization,Math.abs(w.reduce((a,b)=>a+b/s,0)-1));
   if(Math.abs(low-lo2)>1e-8||Math.abs(up-up2)>1e-8)throw Error("tail discrepancy");
   return {low,up};
 }
 const modes=[{id:"R2",ratio:2,K:1},{id:"R1.5",ratio:1.5,K:1},{id:"R3",ratio:3,K:1},{id:"R2K1.25",ratio:2,K:1.25}];
 function label(a,b,mode){let U=a.hi+b.hi,l=Math.max(0,U-b.n),h=Math.min(a.n,U);
   if(l===h)return {label:"unresolved",direction:0,degenerate:true};
   let lim=Math.log(mode.ratio),bias=2*Math.log(mode.K),small=lim-bias,large=lim+bias;
   let lo=small>0?dist(a.n,b.n,U,a.hi,-small):null,hi=small>0?dist(a.n,b.n,U,a.hi,small):null,ls=mode.K===1?lo:dist(a.n,b.n,U,a.hi,-large),hs=mode.K===1?hi:dist(a.n,b.n,U,a.hi,large);
   let eq=lo&&hi&&lo.up<=.05&&hi.low<=.05,sepLo=ls.low<=.05,sepHi=hs.up<=.05;
   if(eq&&(sepLo||sepHi)||sepLo&&sepHi)throw Error("overlap labels");
   return {label:eq?"equivalent":sepLo||sepHi?"separated":"unresolved",direction:sepLo?-1:sepHi?1:0,tails:{eqLow:lo?.up??null,eqHigh:hi?.low??null,sepLow:ls.low,sepHigh:hs.up},degenerate:false}
 }
 let pairs=[];
 for(let [k,rows] of panels){if(uniq(rows.map(r=>r.species)).length!==rows.length)throw Error("duplicate species "+k);if(rows.some(r=>Math.abs(r.e-rows[0].e)>1e-9))throw Error("effort "+k);let [method,forest,condition]=k.split("|");rows.sort((a,b)=>a.species.localeCompare(b.species));for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){let a=rows[i],b=rows[j],id=pair(a.species,b.species),t=traits.get(id);if(!t)throw Error("pair");let gap=Math.log((a.hi+.5)/(a.lo+.5))-Math.log((b.hi+.5)/(b.lo+.5));let tags=method==="capture"?Object.fromEntries(modes.map(m=>[m.id,label(a,b,m)])):null;
 pairs.push({method,forest,condition,pair:id,a:a.species,b:b.species,counts:[a.lo,a.hi,b.lo,b.hi],effort:a.e,minCount:Math.min(a.n,b.n),gap,...t,tags});audit.conditionRows++;if(tags?.R2.degenerate)audit.degenerate++}}
 const counts=(z)=>({rows:z.length,pairs:uniq(z.map(r=>r.pair)).length,taxa:uniq(z.flatMap(r=>[r.a,r.b])).length,forests:uniq(z.map(r=>r.forest)).length});
 function summaries(z,id,gkey){let out={};for(let g of ["LL","HL","LH","HH","extreme"]){let zz=z.filter(r=>g==="extreme"?r.extreme:r[gkey]===g),fs=uniq(zz.map(r=>r.forest));let by=fs.map(f=>{let x=zz.filter(r=>r.forest===f);let ps=uniq(x.map(r=>r.pair));let meanPair=fun=>avg(ps.map(p=>avg(x.filter(r=>r.pair===p).map(fun))));return {forest:f,...counts(x),eq:id?meanPair(r=>+(r.tags[id].label==="equivalent")):null,sep:id?meanPair(r=>+(r.tags[id].label==="separated")):null,unresolved:id?meanPair(r=>+(r.tags[id].label==="unresolved")):null,withinMargin:meanPair(r=>+(Math.abs(r.gap)<=Math.log(2))),meanAbsGap:meanPair(r=>Math.abs(r.gap))}});
   out[g]={...counts(zz),raw:id?Object.fromEntries(["equivalent","separated","unresolved"].map(l=>[l,zz.filter(r=>r.tags[id].label===l).length])):null,means:Object.fromEntries(["eq","sep","unresolved","withinMargin","meanAbsGap"].map(x=>[x,id||["withinMargin","meanAbsGap"].includes(x)?avg(by.map(r=>r[x])):null])),byForest:by};
 }
 const f=out.HH.byForest.filter(r=>out.LL.byForest.some(s=>s.forest===r.forest)).map(r=>({forest:r.forest,delta:id?r.eq-out.LL.byForest.find(s=>s.forest===r.forest).eq:null,deltaGap:r.meanAbsGap-out.LL.byForest.find(s=>s.forest===r.forest).meanAbsGap}));
 return {groups:out,matched:{forests:f.length,rows:f,meanEqDelta:id?avg(f.map(r=>r.delta)):null,deleteEqRange:id&&f.length>1?[Math.min(...f.map((_,i)=>avg(f.filter((_,j)=>i!==j).map(r=>r.delta)))),Math.max(...f.map((_,i)=>avg(f.filter((_,j)=>i!==j).map(r=>r.delta))))]:null,meanGapDelta:avg(f.map(r=>r.deltaGap))}};
 }
 function recurrence(z,id){
 const out=[];for(let p of uniq(z.map(r=>r.pair))){let a=z.filter(r=>r.pair===p),fs=uniq(a.map(r=>r.forest));let rows=fs.map(f=>{let r=a.filter(x=>x.forest===f);let ll=r.map(x=>x.tags[id]);let status=ll.every(x=>x.label==="equivalent")?"equivalent":ll.every(x=>x.label==="separated"&&x.direction===ll[0].direction)?"separated":"unresolved";return {forest:f,status,direction:status==="separated"?ll[0].direction:0,panels:r.map(x=>({condition:x.condition,counts:x.counts,gap:x.gap,label:x.tags[id].label}))}});let E=rows.filter(x=>x.status==="equivalent").length,S=rows.filter(x=>x.status==="separated").length;out.push({pair:p,group:a[0].group,extreme:a[0].extreme,forests:fs.length,equivalent:E,separated:S,unresolved:fs.length-E-S,recurrent:E>=2&&S===0,allEquivalent:E>=2&&E===fs.length,rows})}
 return {eligibleRepeated:out.filter(r=>r.forests>=2).length,recurrent:out.filter(r=>r.recurrent),HHrepeated:out.filter(r=>r.forests>=2&&r.group==="HH").length,HHrecurrent:out.filter(r=>r.recurrent&&r.group==="HH").length,HHallEquivalent:out.filter(r=>r.allEquivalent&&r.group==="HH").length,HHsingleForestEquivalent:out.filter(r=>r.group==="HH"&&r.equivalent>=1).length,byPair:out};
 }
 let arms=[];for(let method of ["capture","acoustic"])for(let setting of ["primary","count10","count20","vouchers2"]){let z=pairs.filter(r=>r.method===method&&r.minCount>=(setting==="count10"?10:setting==="count20"?20:5)&&(setting!=="vouchers2"||r.minVouchers>=2));
 for(let g of ["different","same"]){let a=z.filter(r=>r.sameGenus===(g==="same"));let mm=method==="capture"?["R2","R1.5","R3","R2K1.25"]:[null];
 for(let id of mm){arms.push({method,setting,genus:g,margin:id,...counts(a),...summaries(a,id,"group"),recurrence:id?recurrence(a,id):null})}}
 }
 return {roster:t,scale,thresholds,audit,pairs,arms,ARdiagnostic:summaries(pairs.filter(r=>r.method==="capture"&&!r.sameGenus),"R2","groupAR")};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(analyze(...process.argv.slice(2).map(x=>fs.readFileSync(x,'utf8')))));}
module.exports=analyze;
