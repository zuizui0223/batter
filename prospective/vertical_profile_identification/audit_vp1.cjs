// node audit_vp1.cjs SOURCE.json VP1_RESULT.json
const audit=function(source,saved){
  let checks=0,maximum=0,polygonCases=0;const sum=a=>a.reduce((s,x)=>s+x,0),normalize=a=>a.map(x=>x/sum(a)),ok=(v,msg)=>{checks++;if(!v)throw Error(msg)},near=(a,b,msg,tol=1e-8)=>{let d=Math.abs(a-b);maximum=Math.max(maximum,d);ok(Number.isFinite(d)&&d<=tol,msg+": "+d)},mom=q=>{let m=sum(q.map((x,i)=>x*i/2)),w=sum(q.map((x,i)=>x*(i/2-m)**2))/(m*(1-m));return [m,w]};
  function independent(p,K){
    if(K===1){let [m,w]=mom(p);return {M:[m,m],W:[w,w]}}
    // Independently construct polygon by intersections of all ratio half-planes in q0,q1.
    const basis=[[1,0,0],[0,1,0],[-1,-1,1]],lines=[];
    for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)lines.push(basis[i].map((x,k)=>x/p[i]-K*basis[j][k]/p[j]));
    let vertices=[];
    for(let i=0;i<lines.length;i++)for(let j=i+1;j<lines.length;j++){
      let [a,b,c]=lines[i],[d,e,f]=lines[j],det=a*e-b*d;if(Math.abs(det)<1e-12)continue;
      let x=(b*f-c*e)/det,y=(c*d-a*f)/det,z=1-x-y;
      if([x,y,z].every(v=>v>0)&&lines.every(([a,b,c])=>a*x+b*y+c<=1e-8)&&!vertices.some(v=>Math.max(Math.abs(v[0]-x),Math.abs(v[1]-y))<1e-11))vertices.push([x,y,z]);
    }
    ok(vertices.length===6,"6 independently intersected vertices");polygonCases++;
    let c=normalize([sum(vertices.map(v=>v[0])),sum(vertices.map(v=>v[1])),sum(vertices.map(v=>v[2]))]);
    vertices.sort((a,b)=>Math.atan2(a[1]-c[1],a[0]-c[0])-Math.atan2(b[1]-c[1],b[0]-c[0]));
    let ms=vertices.map(v=>mom(v)[0]),ws=vertices.map(v=>mom(v)[1]),maxW=Math.max(...ws);
    // W quasiconcave along edges, so maximize by independent ternary search.
    for(let i=0;i<6;i++){let a=vertices[i],b=vertices[(i+1)%6],w=t=>mom(a.map((x,j)=>x+(b[j]-x)*t))[1],l=0,r=1;for(let k=0;k<80;k++){let t=(2*l+r)/3,u=(l+2*r)/3;if(w(t)<w(u))l=t;else r=u}maxW=Math.max(maxW,w((l+r)/2))}
    return {M:[Math.min(...ms),Math.max(...ms)],W:[Math.min(...ws),maxW]}
  }
  let expected=0;
  for(let summary of saved.summaries){let cohort=source.sources[summary.source].filter(r=>r.counts.every(a=>sum(a)>=summary.cut)&&r.effort.every(a=>a.every(x=>x>0))),rows=saved.rows.filter(r=>r.source===summary.source&&r.cut===summary.cut&&r.h===summary.h);expected+=cohort.length;ok(rows.length===cohort.length&&rows.length===summary.n,"roster size");ok(new Set(rows.map(x=>x.species)).size===rows.length,"unique roster");
    for(let r of rows){let original=cohort.find(s=>s.species===r.species);ok(!!original&&JSON.stringify(original.counts)===JSON.stringify(r.counts)&&JSON.stringify(original.effort)===JSON.stringify(r.effort),"source exact");
      let p=original.counts.map((a,i)=>normalize(a.map((x,j)=>(x+summary.h)/original.effort[i][j])));
      for(let i=0;i<2;i++)for(let j=0;j<3;j++)near(p[i][j],r.p[i][j],"profile",1e-12);
      let logs=p[0].map((x,i)=>Math.log(p[1][i])-Math.log(x));near(Math.exp((Math.max(...logs)-Math.min(...logs))/2),r.Kmin,"Kmin");
      for(let i=0;i<2;i++){let m=mom(p[i]);for(let j=0;j<2;j++)near(m[j],r.observed[i][j],"observed moment");let top=p[i][2];near(r.topBand[i].W[0],top/(1+top),"two-band minimum");near(r.topBand[i].W[1],1,"two-band maximum");}
      for(let s of r.scenarios){ok(s.incompatible===(s.K<r.Kmin-1e-10),"K comparison");for(let i=0;i<2;i++){let v=independent(p[i],s.K),o=i?s.B:s.A;for(let k of ["M","W"])for(let j=0;j<2;j++)near(v[k][j],o[k][j],"independent bound");}for(let k of ["M","W"]){near(s.diff[k][0],s.B[k][0]-s.A[k][1],"difference lower");near(s.diff[k][1],s.B[k][1]-s.A[k][0],"difference upper")}}
    }
    for(let s of summary.byK){let vals=rows.map(r=>r.scenarios.find(x=>x.K===s.K));ok(s.incompatible===vals.filter(x=>x.incompatible).length,"incompatible aggregate");for(let k of ["M","W"]){ok(s[k+"posneg"][0]===vals.filter(x=>x.diff[k][0]>1e-10).length,"positive aggregate");ok(s[k+"posneg"][1]===vals.filter(x=>x.diff[k][1]<-1e-10).length,"negative aggregate")}}
  }
  ok(expected===saved.rows.length,"all rows");
  return {checks,maximum,polygonCases,rows:expected,method:"independent ratio-halfplane intersections and edge ternary search; exact source and grouped sign replay",standalone_node_not_executed:true}
};
if(require.main===module){const fs=require('node:fs');console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),JSON.parse(fs.readFileSync(process.argv[3],'utf8'))),null,2))}
module.exports=audit;
