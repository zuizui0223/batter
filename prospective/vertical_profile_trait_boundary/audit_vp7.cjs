// node audit_vp7.cjs VP7_INPUT.json VP7_RESULT.json
function audit(inp,r){
let checks=0,max=0;const ok=(v,m)=>{checks++;if(!v)throw Error(m)},near=(a,b,m)=>{if(a===null||b===null){ok(a===b,m);return}let e=Math.abs(a-b);max=Math.max(max,e);ok(Number.isFinite(e)&&e<1e-9,m+" "+e)},avg=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null,sum=a=>a.reduce((s,x)=>s+x,0),sign=x=>Math.abs(x)<1e-12?0:Math.sign(x);
for(const a of r.arms){const h=a.setting.h??.5;
 for(const [name,rows] of Object.entries(a.panels)){
   let source=inp[name==="Europe"?"E":name==="Guiana"?"T":"M"];ok(new Set(rows.map(r=>r.species)).size===rows.length,"unique rows");for(const t of rows){let x=source.find(z=>z.species===t.species);ok(!!x,"source species");if(name==="Menzel"){for(const key of ["upper","lower","AR","WL"])near(t[key],x[key],"Menzel "+key);near(t.y,Math.log(x.upper)-Math.log(x.lower),"Menzel log");}else{let upper=x.counts.at(-1),lower=a.setting.full&&name==="Europe"?sum(x.counts.slice(0,-1)):x.counts[0];near(upper,t.upper,"upper");near(lower,t.lower,"lower");near(Math.log(upper+h)-Math.log(lower+h*(a.setting.full&&name==="Europe"?4:1)),t.y,"log");let c=x.traits.find(t=>Number.isFinite(t.f.AR)&&Number.isFinite(t.f.PF));near(t.AR,c.f.AR,"AR");near(t.PF,c.f.PF,"PF");}}
 }
 for(const [k,ds] of Object.entries(a.D))for(const [n,d] of Object.entries(ds)){
   if(d.status!=="EXECUTED"){ok(d.n<4||d.genera<3,"gate");continue}
   let rows=d.rows,pairs=d.pairs,sort=rows.map(x=>({species:x.species,x:k==="PF"?-x[k]:x[k]})).sort((a,b)=>a.x-b.x),rank=new Map();
   for(let i=0;i<sort.length;){let j=i+1;while(j<sort.length&&sort[j].x===sort[i].x)j++;for(let z=i;z<j;z++)rank.set(sort[z].species,(i+j-1)/2/(rows.length-1));i=j}
   let expected=[];for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){let x=rows[i],y=rows[j],p=pairs.find(p=>p.a===x.species&&p.b===y.species);ok(!!p,"pair join");let dx=rank.get(x.species)-rank.get(y.species),dy=x.y-y.y;near(dx,p.x,"rank");near(dy,p.y,"response");near(sign(dx)*sign(dy),p.correct,"direction");expected.push({x:dx,y:dy,ga:x.genus,gb:y.genus,rows:[x,y]})}
   near(pairs.length,expected.length,"pairs");
   function concordance(z,s){let p=z.filter(x=>sign(x.x)),n=p.length,c=p.filter(x=>sign(x.x)*sign(x.y)===1).length,w=p.filter(x=>sign(x.x)*sign(x.y)===-1).length,t=n-c-w;near(n,s.n,"n");near(c,s.correct,"correct");near(w,s.wrong,"wrong");near(t,s.ties,"ties");near(n?(c+t*.5)/n:null,s.concordance,"c");}
   concordance(expected,d.all);concordance(expected.filter(x=>x.ga!==x.gb),d.different);concordance(expected.filter(x=>x.ga===x.gb),d.within);
   for(let l of d.loo)concordance(expected.filter(x=>x.ga!==l.genus&&x.gb!==l.genus),l);
   for(let b of [...d.conditional,...(d.rounding??[])]){
     let c=0,w=0,u=0;for(let p of expected.filter(x=>sign(x.x))){let [x,y]=p.rows;
       // Independently compare extreme odds ratios, instead of log intervals.
       let ratioLo,ratioHi;
       if(b.rounding){ratioLo=(x.upper-.005)*(y.lower-.005)/((x.lower+.005)*(y.upper+.005));ratioHi=(x.upper+.005)*(y.lower+.005)/((x.lower-.005)*(y.upper-.005))}
       else ratioLo=ratioHi=Math.exp(p.y);
       ratioLo/=b.K*b.K;ratioHi*=b.K*b.K;
       let z=ratioLo>1+1e-12?1:ratioHi<1-1e-12?-1:0;
       if(z===0)u++;else if(z===sign(p.x))c++;else w++;
     }near(c,b.correct,"K c");near(w,b.wrong,"K w");near(u,b.unresolved,"K u");
   }
 }
 for(const [k,held] of Object.entries(a.held))for(const [n,p] of Object.entries(held))for(const [mode,f] of Object.entries(p)){
  let domain=k==="AR_strict"?Object.fromEntries(Object.entries(a.D.AR).filter(([n])=>n!=="Menzel")):a.D[k],tr=Object.entries(domain).filter(([name,d])=>name!==n&&d.status==="EXECUTED");
  if(f.status!=="EXECUTED"){ok(!tr.length||domain[n].status!=="EXECUTED","fit gate");continue}
  let X=0,Y=0;for(let [_,d] of tr)for(let p of d.pairs){let wt=1/(tr.length*d.pairs.length);X+=wt*p.x*p.x;Y+=wt*p.x*p.y;}
  let b=Y/(X+.1);if(mode==="constrained")b=Math.max(0,b);near(b,f.b,"fit replay");ok(!f.train.includes(n)&&f.train.length===tr.length,"holdout");let rows=domain[n].pairs;
  for(const [i,p] of rows.entries())near(f.rows[i].pred,b*p.x,"prediction");
  function score(rows,z){let N=avg(rows.map(p=>p.y*p.y)),M=avg(rows.map(p=>(p.y-b*p.x)**2));near(N,z.N,"N");near(M,z.M,"M");near(N-M,z.gain,"gain");near(N>0?1-M/N:null,z.relative,"relative");near(avg(rows.map(p=>{let a=sign(b*p.x),c=sign(p.y);return a===0||c===0?.5:+(a===c)})),z.accuracy,"accuracy");}
  score(rows,f);for(let d of f.deletion)score(rows.filter(x=>x.ga!==d.genus&&x.gb!==d.genus),d);
 }
}
return {checks,maxerror:max,scope:"Independent saved-row regrouping, rank order, rounded rate ratio bounds, hold-study ridge replay and metrics; not original source extraction or independent ecological replication."};
}
if(require.main===module){let fs=require('node:fs');console.log(JSON.stringify(audit(...process.argv.slice(2,4).map(f=>JSON.parse(fs.readFileSync(f,'utf8')))),null,2))}module.exports=audit;
