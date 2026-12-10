// node audit_vp6.cjs DIRECTORY
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const specs=[["parent_H",0.1,"4c5b2fa8ea42634c45a9f9ce2aef18a682740bb6"],["parent_H",0.25,"bbab527088a49f1bc220a7fa50d076e413d63d84"],["parent_H",0.4,"13aeb6eeb406297a268467a7077e886dac1ab980"],["reference_H",0.1,"3e3793ebec9fcb15109ed1e4e0eafb1e653ce251"],["reference_H",0.25,"7815d2618a3a22d19f08828197b27d9122642f73"],["reference_H",0.4,"3e1131c33a3beec151733082a6eb3172cfc870e3"],["parent_equal",0.1,"15e6eaca8daa04722aa53dfea07e6318692f76a2"],["parent_equal",0.25,"c2b928766be904bc91e5eb56ee960d40263b11c4"],["parent_equal",0.4,"0ccde9288b86f3f8e9bcf2c74da353e85b49c251"]];
function audit(csvs,summary,specs){
 let checks=0,max=0,nrows=0;const assert=(a,m)=>{checks++;if(!a)throw Error(m)},near=(x,y,m)=>{const e=Math.abs(x-y);max=Math.max(max,e);assert(Number.isFinite(e)&&e<=1e-9,m+" "+e)};
 const mean=a=>a.reduce((s,x)=>s+x,0)/a.length,axes=["AR","PF","plant","joint"],sign=x=>x>1e-10?1:x< -1e-10?-1:0,region=r=>r.lat< -15?"south_lt15":r.lat< -5?"south_15_5":r.lat<5?"equatorial":"north_ge5";
 // Different rank implementation: direct counting of strictly smaller and tied values.
 const rank=a=>a.map(x=>{let n=0,t=0;for(let y of a){n+=+(y<x);t+=+(y===x)}return n+(t-1)*.5});
 function rho(a,b){const x=rank(a),y=rank(b),mx=mean(x),my=mean(y);let xx=0,yy=0,xy=0;for(let i=0;i<x.length;i++){let u=x[i]-mx,v=y[i]-my;xx+=u*u;yy+=v*v;xy+=u*v}return xx*yy>0?xy/Math.sqrt(xx*yy):null}
 function jacc(a,b,rows){let k=Math.ceil(a.length*.25);let cutoff=x=>x.map((v,i)=>[v,rows[i].parent]).sort((a,b)=>b[0]-a[0]||a[1]-b[1]).slice(0,k).map(x=>x[1]);let x=cutoff(a),y=cutoff(b),inter=x.filter(id=>y.includes(id)).length;return inter/(x.length+y.length-inter)}
 function agg(rows,s){
  near(rows.length,s.n,"group rows");for(let k of ["A","nonA","meanAweight"])near(mean(rows.map(r=>r[{A:"aA",nonA:"aN",meanAweight:"wA"}[k]])),s.allocation[k],"allocation");
  near(mean(rows.map(r=>r.MI0)),s.MI.baseline,"MI baseline");near(mean(rows.map(r=>(1-r.m)*r.MI0)),s.MI.uniform,"MI uniform");near(mean(rows.map(r=>r.MI)),s.MI.target,"MI target");
  for(let k of axes){let z=s.axes[k],b=rows.map(r=>r["base_"+k]),v=rows.map(r=>r["F_"+k]),u=rows.map(r=>(1-r.m)*r["base_"+k]),d=v.map((x,i)=>x-b[i]),e=v.map((x,i)=>x-u[i]);for(let [key,arr] of [["baseline",b],["uniform",u],["target",v],["boundary",rows.map(r=>r["boundary_"+k])],["inside",rows.map(r=>r["inside_"+k])],["delta_base",d],["delta_uniform",e]])near(mean(arr),z[key],key);
   near(d.filter(x=>x>1e-10).length,z.increase_base,"inc base");near(d.filter(x=>x< -1e-10).length,z.decrease_base,"dec base");near(e.filter(x=>x>1e-10).length,z.increase_uniform,"inc uni");near(e.filter(x=>x< -1e-10).length,z.decrease_uniform,"dec uni");
   let sr=rho(b,v);if(sr===null||z.rank_rho===null)assert(sr===z.rank_rho,"null rho");else near(sr,z.rank_rho,"rank rho");near(jacc(b,v,rows),z.top_quartile_J,"top J");
  }
  near(rows.filter(r=>sign(r.F_AR-r.base_AR)*sign(r.F_PF-r.base_PF)===-1).length,s.PF_AR_opposite,"opposite");
 }
 const receipts=[];
 for(let k=0;k<specs.length;k++){const [mode,m,sha]=specs[k],csv=csvs[k];let [header,...lines]=csv.trim().split(/\r?\n/);let h=header.split(",");const rows=lines.map(l=>{const a=l.split(",").map(Number);assert(a.length===h.length&&a.every(Number.isFinite),"finite csv row");return Object.fromEntries(h.map((x,i)=>[x,a[i]]))});
  near(rows.length,2435,"file rows");nrows+=rows.length;assert(new Set(rows.map(r=>r.parent+"|"+r.OR)).size===rows.length,"unique rows");
  for(let r of rows){near(r.m,m,"scenario m");near(r.low+r.upper+r.m,1,"all mass");near(r.wA*r.aA+(1-r.wA)*r.aN,m,"above mass");near((r.aA/(1-r.aA))/(r.aN/(1-r.aN)),r.OR,"OR");for(let a of axes){near(r["boundary_"+a]+r["inside_"+a],r["F_"+a],"FD partition");assert(r["F_"+a]>=-1e-10&&r["F_"+a]<=1+1e-10,"FD support");if(r.OR===1){near(r["F_"+a],(1-r.m)*r["base_"+a],"uniform dilution");near(r["boundary_"+a],0,"uniform boundary")}}if(r.OR===1)near(r.MI,(1-r.m)*r.MI0,"uniform MI");}
  for(let OR of [1,2,4,8,.25]){let z=rows.filter(r=>r.OR===OR);let s=summary.summaries[mode][m+"|"+OR];near(z.length,487,"scenario support");agg(z,s);for(let [key,v] of Object.entries(s.regions))agg(z.filter(r=>region(r)===key),v)}
  receipts.push({mode,m,sha,rows:rows.length,bytes:csv.length});
 }
 return {checks,max_abs_error:max,rows:nrows,files:receipts,scope:"Independent saved CSV reaggregation including all summary cells, geographic ranks and top-quartile Jaccard, masses, FD partitions; not independent ecological validation or raw-data refit."};
}
if(require.main===module){let d=process.argv[2],csvs=specs.map(([mode,m,sha])=>{let b=fs.readFileSync(path.join(d,mode+'_'+m+'.csv')),s=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');if(s!==sha)throw Error('hash mismatch');return b.toString('utf8')});console.log(JSON.stringify(audit(csvs,JSON.parse(fs.readFileSync(path.join(d,'VP6_RESULT.json'),'utf8')),specs),null,2))}
module.exports=audit;
