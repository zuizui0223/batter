// VP6 conditional scenario; node vp6.cjs H.csv species.csv parents.csv summary.json observed_species_strategy.csv OUTDIR
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const pins=["a6ea90ea7cad52eb83c233bbd9b41220f2217b1f","be1dbca89036a6d97804355fe274052a72928824","2f30a2b834d62ff4ae92b66b7622a79f38bcf6fe","e7fccbef9d4437509372a233d0ac8d29c1014668","cd6ff6b0c3bddb43e74635995e8fe47d1da34c0c"];
function compute(inputs){
 const [hc,sc,pc,summ,gc]=inputs;const sum=a=>a.reduce((s,x)=>s+x,0),avg=a=>sum(a)/a.length;
 const parse=s=>{let [h,...r]=s.trim().split(/\r?\n/).map(l=>l.split(","));return r.map(a=>{if(a.length!==h.length)throw Error("csv width");return Object.fromEntries(h.map((x,i)=>[x,a[i]]))})};
 const H=parse(hc),S=parse(sc),P=parse(pc),G=parse(gc),info=JSON.parse(summ),axis=["AR","PF","plant","joint"],tol=1e-9;let checks=0,maximum=0;
 const ok=(x,m)=>{checks++;if(!x)throw Error(m)},near=(x,y,m)=>{let e=Math.abs(x-y);checks++;maximum=Math.max(maximum,e);if(!Number.isFinite(e)||e>tol)throw Error(m+" "+e)};
 ok(H.length===10563&&S.length===25&&P.length===491,"source counts");ok(new Set(H.map(x=>x.parent+"|"+x.species)).size===H.length,"unique incidences");
 const sm=new Map(S.map(x=>[x.species,x])),gm=new Map(G.map(x=>[x.species,x])),hp=Object.groupBy(H,x=>x.parent);
 ok(S.every(s=>gm.has(s.species)&&+s.AR>0&&+s.PF>0&&Number.isFinite(+s.plant_fraction)),"source traits");ok(S.filter(s=>gm.get(s.species).foraging_stratum==="A").length===7,"A labels");
 let vals=S.map(s=>[Math.log(+s.AR),Math.log(+s.PF),+s.plant_fraction]),means=[0,1,2].map(j=>avg(vals.map(x=>x[j]))),stds=[0,1,2].map(j=>Math.sqrt(avg(vals.map(x=>(x[j]-means[j])**2))));
 const traits=new Map(S.map((s,i)=>[s.species,vals[i].map((x,j)=>(x-means[j])/stds[j])]));
 const expit=x=>1/(1+Math.exp(-x)),env=info.refEnvironment;
 for(const s of S)near(expit(+s.alpha),+s.q_ref,"reference alpha");
 let parents=P.map(r=>{
  let hh=hp[r.parent];ok(hh&&hh.length===+r.n&&hh.every(x=>+x.H>0&&+x.H<=1&&sm.has(x.species)),"parent roster");
  let ca=(+r.canopy-env.canopy.mean)/env.canopy.sd,pr=(+r.profile-env.profile.mean)/env.profile.sd;
  let species=hh.map(x=>{let s=sm.get(x.species),q=expit(+s.alpha+ca*(+s.ARreported_canopy+ +s.PFreported_canopy+ +s.plant_canopy)+pr*(+s.ARreported_profile+ +s.PFreported_profile+ +s.plant_profile));
   ok(Number.isFinite(q)&&q>0&&q<1,"valid parent q");return {name:x.species,H:+x.H,A:gm.get(x.species).foraging_stratum==="A",q,ref:+s.q_ref,t:traits.get(x.species)}});
  return {parent:+r.parent,lat:+r.lat,lon:+r.lon,canopy:+r.canopy,profile:+r.profile,n:+r.n,fine_cells:+r.fine_cells,stored_upper:+r.upper_mass,species};
 });
 ok(parents.reduce((s,r)=>s+r.n*r.fine_cells,0)===412987,"original incidence support");
 let eligible=parents.filter(r=>r.n>=5&&r.species.some(s=>s.A)&&r.species.some(s=>!s.A)).sort((a,b)=>a.parent-b.parent);ok(eligible.length===487,"eligible support");
 let discrepancies=parents.map(r=>sum(r.species.map(s=>s.H*s.q))/sum(r.species.map(s=>s.H))-r.stored_upper);
 const modes=[{key:"parent_H",equal:false,ref:false},{key:"reference_H",equal:false,ref:true},{key:"parent_equal",equal:true,ref:false}];
 let ledgers={},summaries={};const levels=[.10,.25,.40],ORs=[1,2,4,8,.25],ent=x=>x>0?-x*Math.log(x):0;
 function solveA(p,sp,m,OR){if(OR===1)return sp.map(()=>m);let wA=sum(p.map((x,i)=>sp[i].A?x:0)),lo=-50,hi=50;for(let n=0;n<60;n++){let b=(lo+hi)/2,val=wA*expit(b+Math.log(OR))+(1-wA)*expit(b);if(val<m)lo=b;else hi=b;}return sp.map(s=>expit((lo+hi)/2+(s.A?Math.log(OR):0)))}
 function partition(p,ts,profs,V,mu,pairDistances){
  let k=profs[0].length,w=Array(k).fill(0),C=Array.from({length:k},()=>[0,0,0]),econd=0;
  for(let i=0;i<p.length;i++){near(sum(profs[i]),1,"species profile mass");for(let j=0;j<k;j++){let v=p[i]*profs[i][j];w[j]+=v;econd+=p[i]*ent(profs[i][j]);for(let a=0;a<3;a++)C[j][a]+=v*ts[i][a]}}
  near(sum(w),1,"state mass");ok(w.every(x=>x>0),"nonempty state");
  const centroid=C.map((a,j)=>a.map(x=>x/w[j]));
  let between=[0,0,0],within=[0,0,0],pairwithin=[0,0,0],boundary=[0,0,0],inside=[0,0,0];
  for(let a=0;a<3;a++)for(let j=0;j<k;j++)between[a]+=w[j]*(centroid[j][a]-mu[a])**2;
  for(let i=0;i<p.length;i++)for(let j=0;j<k;j++)for(let a=0;a<3;a++)within[a]+=p[i]*profs[i][j]*(ts[i][a]-centroid[j][a])**2;
  // Independent pairwise squared-distance within-layer Rao/2, evaluated per axis.
  for(let i=0;i<p.length;i++)for(let l=i+1;l<p.length;l++){
   let coeff=0;for(let j=0;j<k;j++)coeff+=p[i]*p[l]*profs[i][j]*profs[l][j]/w[j];
   for(let a=0;a<3;a++)pairwithin[a]+=coeff*pairDistances[i][l][a];
  }
  for(let a=0;a<3;a++){
   near(within[a],pairwithin[a],"pairwise within");near(between[a]+within[a],V[a],"total variance");
   if(k===3){let ci=(C[0][a]+C[1][a])/(w[0]+w[1]);boundary[a]=w[2]*(centroid[2][a]-mu[a])**2+(w[0]+w[1])*(ci-mu[a])**2;inside[a]=w[0]*(centroid[0][a]-ci)**2+w[1]*(centroid[1][a]-ci)**2;near(boundary[a]+inside[a],between[a],"nested partition")}
  }
  let frac=v=>[...v.map((x,a)=>x/V[a]),sum(v)/sum(V)],F=frac(between);ok(F.every(x=>x>=-tol&&x<=1+tol),"fraction range");
  let MI=sum(w.map(ent))-econd;ok(MI>=-tol,"MI positive");
  return {w,F,MI,boundary:frac(boundary),inside:frac(inside)};
 }
 const sign=x=>x>1e-10?1:x< -1e-10?-1:0;
 function ranks(xs){let arr=xs.map((x,i)=>({x,i})).sort((a,b)=>a.x-b.x),r=Array(xs.length);for(let i=0;i<arr.length;){let j=i+1;while(j<arr.length&&arr[j].x===arr[i].x)j++;for(let k=i;k<j;k++)r[arr[k].i]=(i+j-1)/2;i=j}return r}
 function spearman(a,b){let x=ranks(a),y=ranks(b),mx=avg(x),my=avg(y),den=Math.sqrt(sum(x.map(v=>(v-mx)**2))*sum(y.map(v=>(v-my)**2)));return den?sum(x.map((v,i)=>(v-mx)*(y[i]-my)))/den:null}
 function topJ(a,b,ids){let n=Math.ceil(a.length/4);let top=x=>new Set(x.map((v,i)=>({v,id:ids[i]})).sort((a,b)=>b.v-a.v||a.id-b.id).slice(0,n).map(x=>x.id));let A=top(a),B=top(b),c=[...A].filter(x=>B.has(x)).length;return c/(2*n-c)}
 const band=r=>r.lat< -15?"south_lt15":r.lat< -5?"south_15_5":r.lat<5?"equatorial":"north_ge5";
 for(let mode of modes){
  let rows=[];
  for(let r of eligible){
   let sp=r.species,ps=sp.map(x=>mode.equal?1:x.H),p=ps.map(x=>x/sum(ps)),qs=sp.map(x=>mode.ref?x.ref:x.q),ts=sp.map(x=>x.t);
   const mu=[0,1,2].map(a=>sum(p.map((v,i)=>v*ts[i][a]))),V=[0,1,2].map(a=>sum(p.map((v,i)=>v*(ts[i][a]-mu[a])**2)));
   ok(V.every(v=>v>1e-12),"trait variation");
   let pd=ts.map((x,i)=>ts.map(y=>x.map((z,a)=>(z-y[a])**2)));
   for(let a=0;a<3;a++){let v=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)v+=p[i]*p[j]*pd[i][j][a];near(v,V[a],"pooled pairwise Rao")}
   const base=partition(p,ts,qs.map(q=>[1-q,q]),V,mu,pd);
   let wA=sum(p.map((v,i)=>sp[i].A?v:0));
   for(let m of levels)for(let OR of ORs){
    let a=solveA(p,sp,m,OR),pr=qs.map((q,i)=>[(1-a[i])*(1-q),(1-a[i])*q,a[i]]);let part=partition(p,ts,pr,V,mu,pd);
    near(part.w[2],m,"fixed above mass");
    if(OR===1){for(let j=0;j<4;j++){near(part.F[j],(1-m)*base.F[j],"uniform dilution");near(part.boundary[j],0,"uniform boundary")}near(part.MI,(1-m)*base.MI,"uniform MI")}
    let aA=a[sp.findIndex(x=>x.A)],aN=a[sp.findIndex(x=>!x.A)];
    near((aA/(1-aA))/(aN/(1-aN)),OR,"odds contrast");near(wA*aA+(1-wA)*aN,m,"group mass");
    rows.push({parent:r.parent,lat:r.lat,lon:r.lon,n:r.n,m,OR,wA,aA,aN,low:part.w[0],upper:part.w[1],base:base.F,F:part.F,boundary:part.boundary,inside:part.inside,MI0:base.MI,MI:part.MI});
   }
  }
  ledgers[mode.key]=rows;
  function stats(rs){let o={n:rs.length,axes:{},MI:{baseline:avg(rs.map(x=>x.MI0)),uniform:avg(rs.map(x=>(1-x.m)*x.MI0)),target:avg(rs.map(x=>x.MI))},allocation:{A:avg(rs.map(x=>x.aA)),nonA:avg(rs.map(x=>x.aN)),meanAweight:avg(rs.map(x=>x.wA))}};for(let j=0;j<4;j++){let b=rs.map(x=>x.base[j]),f=rs.map(x=>x.F[j]),u=rs.map(x=>(1-x.m)*x.base[j]),db=f.map((v,i)=>v-b[i]),du=f.map((v,i)=>v-u[i]),ids=rs.map(x=>x.parent);
   o.axes[axis[j]]={baseline:avg(b),uniform:avg(u),target:avg(f),boundary:avg(rs.map(x=>x.boundary[j])),inside:avg(rs.map(x=>x.inside[j])),delta_base:avg(db),delta_uniform:avg(du),increase_base:db.filter(x=>sign(x)>0).length,decrease_base:db.filter(x=>sign(x)<0).length,increase_uniform:du.filter(x=>sign(x)>0).length,decrease_uniform:du.filter(x=>sign(x)<0).length,rank_rho:spearman(b,f),top_quartile_J:topJ(b,f,ids)};
  }
  o.PF_AR_opposite=rs.filter(x=>sign(x.F[0]-x.base[0])*sign(x.F[1]-x.base[1])===-1).length;return o}
  summaries[mode.key]={};
  for(let m of levels)for(let OR of ORs){let rs=rows.filter(x=>x.m===m&&x.OR===OR);let k=m+"|"+OR;let regions={};for(let b of [...new Set(rs.map(band))])regions[b]=stats(rs.filter(x=>band(x)===b));summaries[mode.key][k]={...stats(rs),regions}}
 }
 const err=discrepancies.map(Math.abs).sort((a,b)=>a-b);return {source:{parents:491,eligible:487,species:25,Hrows:10563,fine_cells:sum(parents.map(x=>x.fine_cells)),incidences:412987,mean_abs_upper_discrepancy:avg(err),max_abs_upper_discrepancy:err.at(-1),p95_abs_upper_discrepancy:err[Math.ceil(.95*err.length)-1],excluded:parents.filter(x=>x.n<5).map(x=>x.parent),trait_means:means,trait_sds:stds,nominal_A:7,nominal_nonA:18},axis,checks,maximum,ledgers,summaries};
}
function write(r,out){fs.mkdirSync(out,{recursive:true});const header=['parent','lat','lon','n','m','OR','wA','aA','aN','low','upper','MI0','MI',...['base','F','boundary','inside'].flatMap(k=>r.axis.map(a=>k+'_'+a))];for(const [mode,rows] of Object.entries(r.ledgers))for(const m of [.1,.25,.4]){let csv=header.join(',')+'\n'+rows.filter(x=>x.m===m).map(x=>[x.parent,x.lat,x.lon,x.n,x.m,x.OR,x.wA,x.aA,x.aN,x.low,x.upper,x.MI0,x.MI,...x.base,...x.F,...x.boundary,...x.inside].join(',')).join('\n')+'\n';fs.writeFileSync(path.join(out,mode+'_'+m+'.csv'),csv)}let {ledgers,...summary}=r;fs.writeFileSync(path.join(out,'VP6_RESULT.json'),JSON.stringify(summary,null,2))}
if(require.main===module){let args=process.argv.slice(2);if(args.length!==6)throw Error('5 source files + output directory');let input=args.slice(0,5).map((f,i)=>{let b=fs.readFileSync(f),sha=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex');if(sha!==pins[i])throw Error('blob hash mismatch '+f);return b.toString('utf8')});write(compute(input),args[5])}module.exports={compute,write};
