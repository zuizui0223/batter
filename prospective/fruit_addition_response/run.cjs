function analyze(s){
 const sum=(a,i)=>a.reduce((t,x)=>t+x[i],0);
 if(s.rows.length!==19||sum(s.rows,2)!==s.total_control||sum(s.rows,3)!==s.total_treatment)throw Error("total mismatch");
 const fruit=s.rows.filter(r=>r[1].includes("F"));if(sum(fruit,2)!==s.fruit_control||sum(fruit,3)!==s.fruit_treatment)throw Error("fruit total mismatch");
 const strict=fruit.filter(r=>!r[1].includes("N"));
 const sets={primary:strict.filter(r=>r[2]>=5&&r[3]>=5),fruit_associated_min5:fruit.filter(r=>r[2]>=5&&r[3]>=5),fruit_core_min10:strict.filter(r=>r[2]>=10&&r[3]>=10),fruit_core_all:strict,fruit_associated_all:fruit,all:s.rows};
 function compute(rows){
  let c=sum(rows,2),t=sum(rows,3);if(!c||!t)return null;
  let q=t/c;
  let per=rows.map(([name,diet,C,T])=>({name,diet,C,T,ratio:C?T/C:null,control_share:C/c,treatment_share:T/t,share_change:T/t-C/c,expected_T:q*C,composition_residual:T-q*C,scale_change:(q-1)*C,count_change:T-C}));
  let tv=per.reduce((a,r)=>a+Math.abs(r.share_change),0)/2;
  let js=per.reduce((a,r)=>{let p=r.control_share,b=r.treatment_share,m=(p+b)/2;return a+(p?p*Math.log(p/m)/2:0)+(b?b*Math.log(b/m)/2:0)},0);
  return {n:rows.length,control:c,treatment:t,total_ratio:q,tv,js,per,positive:per.filter(r=>r.count_change>0).length,negative:per.filter(r=>r.count_change<0).length,tied:per.filter(r=>r.count_change===0).length};
 }
 let results=Object.fromEntries(Object.entries(sets).map(([k,r])=>[k,compute(r)]));
 let p=results.primary,positive=p.per.filter(x=>x.ratio>0).map(x=>x.ratio);
 return {results,primary_ratio_range:Math.max(...positive)/Math.min(...positive),primary_loo:sets.primary.map(r=>({omit:r[0],tv:compute(sets.primary.filter(q=>q!==r)).tv}))};
}
console.log(JSON.stringify(analyze(JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'))),null,2));