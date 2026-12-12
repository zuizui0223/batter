const fs=require('node:fs');
const run=function run(input){
 const sum=a=>a.reduce((s,x)=>s+x,0),assert=(x,m)=>{if(!x)throw Error(m)},orders=["Coleoptera","Lepidoptera","Diptera"],aud={margin_checks:0,mixture_checks:0,max_margin_error:0},layers=["L","U"];
 const H=input.habitats.map(h=>{const o={id:h.id,sites:h.sites,bat:Object.fromEntries(Object.entries(h.bat).map(([k,v])=>[k,+v])),prey:{L:+h.prey.L,U:+h.prey.U,total:+h.prey.total,orders:Object.fromEntries(orders.map(k=>[k,{L:+h.prey[k].L,U:+h.prey[k].U}]))},structure:{midstorey_stems_ha:h.midstorey_stems_ha,canopy_height_m:h.canopy_height_m},literal:h};for(let k of ["bat","prey"]){let e=Math.abs(o[k].L+o[k].U-o[k].total);aud.margin_checks++;aud.max_margin_error=Math.max(e,aud.max_margin_error);assert(e<.011,"rounded margin")};o.prey.orders.other_pooled=Object.fromEntries(layers.map(l=>[l,o.prey[l]-sum(orders.map(k=>o.prey.orders[k][l]))]));for(let l of layers){assert(o.prey.orders.other_pooled[l]>=0,"other biomass");assert(o.prey.orders.other_pooled[l]+1e-9>=+h.prey.Orthoptera[l],"other below Orthoptera");aud.margin_checks++};o.q_bat=o.bat.U/(o.bat.U+o.bat.L);o.q_prey=o.prey.U/(o.prey.U+o.prey.L);o.activity_per_biomass=Object.fromEntries(layers.map(l=>[l,o.bat[l]/o.prey[l]]));return o});
 function bound(a,b,ks){const r=Object.fromEntries(layers.map(l=>[l,ks.map(k=>b.prey.orders[k][l]/a.prey.orders[k][l])]));const lo=Math.min(...r.U)/Math.max(...r.L),hi=Math.max(...r.U)/Math.min(...r.L);
 // Exact corner attainment for independent layer weights and grid check over positive mixtures (same weight set in each layer not required).
 for(let i=0;i<ks.length;i++)for(let j=0;j<ks.length;j++){let z=r.U[i]/r.L[j];assert(z>=lo-1e-12&&z<=hi+1e-12,"corner bound");aud.mixture_checks++}
 // Check 625 deterministic weight combinations against interval, not a proof substitute.
 const samples=Array.from({length:25},(_,i)=>ks.map((_,j)=>((i+1)*(j+3)*17%29)+1));
 for(let w of samples)for(let v of samples){let R=l=>sum(ks.map((k,i)=>(l==="U"?w:v)[i]*b.prey.orders[k][l]))/sum(ks.map((k,i)=>(l==="U"?w:v)[i]*a.prey.orders[k][l]));let z=R("U")/R("L");assert(z>=lo-1e-12&&z<=hi+1e-12,"mixture bound");aud.mixture_checks++}
 return {component_ratios:r,K_min:lo,K_max:hi};
 }
 function interval(s,style,bat=false){let x=+s,half=style==="literal"?0.5*10**(-(s.split(".")[1]?.length??0)):(bat&& !s.includes(".")?.5:.005);return [Math.max(0,x-half),x+half]}
 function ratioInterval(a,b){assert(a[0]>0,"zero lower denominator");return[b[0]/a[1],b[1]/a[0]]}
 function roundBound(a,b,style){
 let r=Object.fromEntries(layers.map(l=>[l,orders.map(k=>ratioInterval(interval(a.literal.prey[k][l],style),interval(b.literal.prey[k][l],style)))]));
 let minL=Math.min(...r.L.map(x=>x[0])),maxU=Math.max(...r.U.map(x=>x[1]));assert(minL>0,"rounding support");
 let U=ratioInterval(interval(a.literal.bat.U,style,true),interval(b.literal.bat.U,style,true)),L=ratioInterval(interval(a.literal.bat.L,style,true),interval(b.literal.bat.L,style,true));return{rounding:style,K_bat_min:U[0]/L[1],K_bat_max:U[1]/L[0],K_prey_max:maxU/minL,min_residual:(U[0]/L[1])/(maxU/minL)};
 }
 let comparisons=[];
 for(let [i,j] of [[0,2],[0,1],[1,2]]){
 let a=H[i],b=H[j],batRat=Object.fromEntries(["L","U","total"].map(l=>[l,b.bat[l]/a.bat[l]])),preyRat=Object.fromEntries(["L","U","total"].map(l=>[l,b.prey[l]/a.prey[l]])),K=batRat.U/batRat.L,KI=preyRat.U/preyRat.L,B=bound(a,b,orders),other=bound(a,b,[...orders,"other_pooled"]);
 let logShift=Math.log(K),parts={upper:Math.log(batRat.U),lower:-Math.log(batRat.L)};assert(Math.abs(parts.upper+parts.lower-logShift)<1e-12,"log identity");
 comparisons.push({from:a.id,to:b.id,batRat,preyRat,K_bat:K,K_total_prey:KI,relative_activity_per_biomass_shift:K/KI,log_odds_shift:logShift,log_shift_components:parts,three_order_bound:{...B,minimum_relative_mismatch:K/B.K_max},pooled_other_point_bound:{...other,minimum_relative_mismatch:K/other.K_max},rounding_sensitivity:[roundBound(a,b,"two_decimal"),roundBound(a,b,"literal")]})
 }
 return {classification:"Published group-mean arithmetic only; no new ecological fit, site-level inference, or causal identification.",audit:aud,habitats:H.map(({literal,...h})=>h),comparisons}
};
const input=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));console.log(JSON.stringify(run(input),null,2));
