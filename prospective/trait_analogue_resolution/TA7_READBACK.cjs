const fs=require('fs');
function audit(j,combos,led){
 const avg=a=>a.length?a.reduce((s,v)=>s+v,0)/a.length:null, group=(a,f)=>{let g=new Map;for(let x of a){let k=f(x);if(!g.has(k))g.set(k,[]);g.get(k).push(x)}return [...g.values()]};
 const keys=["sign_BW","sign_CA","mae_BW","mae_CA"],models=["P","W","D","A","J","B","C"];let checks=0,error=0,rows=0;
 function eq(x,y){if(x===null&&y===null){checks++;return}if(!Number.isFinite(x)||!Number.isFinite(y))throw Error("nonfinite");error=Math.max(error,Math.abs(x-y));checks++}
 function metric(rs,m,k){
   let forestValues=[];
   for(let f of group(rs,r=>r.f)){
     let conditionValues=[];
     for(let h of group(f,r=>r.c)){
       let vals=h.map(r=>{
         if(k==="mae")return Math.abs(r.y-r.pred[m]);
         if(Math.abs(r.y)<1e-12||Math.abs(r.pred[m])<1e-12)return .5;
         return +(Math.sign(r.y)===Math.sign(r.pred[m]));
       });
       conditionValues.push(avg(vals));
     }
     forestValues.push(avg(conditionValues));
   }
   return avg(forestValues);
 }
 for(let item of led){let q=j.per.find(x=>x.species===item.species).variants.find(v=>v.id===item.id&&v.ratioOnly===item.ratioOnly);if(!q)throw Error("variant");rows+=item.rows.length;for(let [k,r] of [["all",item.rows],["high",item.rows.filter(x=>x.high)]]){let s=q[k];if(!r.length){if(s!==null)throw Error("empty");continue}eq(r.length,s.n);for(let m of models)for(let k of ["mae","sign"])eq(metric(r,m,k),s[k][m]);}}
 for(let [key,v] of Object.entries(combos)){
   const [set,kind]=key.split("_");let s=j.ensemble[key],target=j.per.filter(p=>p.variants[0][set]!==null);eq(v.length,s.n);for(let q of v){let chosen=q.ids.map((id,i)=>target[i].variants.find(x=>x.id===id&&x.ratioOnly===(kind==="ratios"))[set]);for(let k of keys){let vals=chosen.map(x=>x[k]);eq(avg(vals),q[k]);eq(vals.filter(x=>x>1e-12).length,q.positive[k]);eq(+(vals.length>1&&vals.every((_,i)=>avg(vals.filter((_,ii)=>i!==ii))>1e-12)),+q.omission_positive[k]);}}
   for(let k of keys){eq(Math.min(...v.map(x=>x[k])),s.ranges[k].min);eq(Math.max(...v.map(x=>x[k])),s.ranges[k].max);eq(avg(v.map(x=>x[k])),s.ranges[k].mean)}
   eq(v.filter(x=>x.sign_BW>0&&x.sign_CA>0).length,s.both_positive);
   eq(v.filter(x=>x.sign_BW>0&&x.sign_CA>0&&x.positive.sign_BW>x.n/2&&x.positive.sign_CA>x.n/2&&x.omission_positive.sign_BW&&x.omission_positive.sign_CA).length,s.ordinal_pattern);
 }
 if(error>1e-12)throw Error("mismatch "+error);return{checks,maxError:error,variant_rows:rows,variant_cases:led.length,combination_cases:Object.values(combos).reduce((s,x)=>s+x.length,0)};
}
const [a,b,out,...rest]=process.argv.slice(2);fs.writeFileSync(out,JSON.stringify(audit(JSON.parse(fs.readFileSync(a)),JSON.parse(fs.readFileSync(b)),rest.flatMap(p=>JSON.parse(fs.readFileSync(p)))),null,2)+'\n',{flag:'wx'});
