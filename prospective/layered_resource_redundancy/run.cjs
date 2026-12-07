const fs=require('fs'),crypto=require('crypto'),zlib=require('zlib'),path=require('path');
function analyze(hText,mText,pText,sText,eText,fText){
const csv=s=>{let [h,...r]=s.trim().split(/\r?\n/).map(x=>x.split(","));return r.map((a,i)=>{if(a.length!==h.length)throw Error("CSV width "+i);return Object.fromEntries(h.map((k,j)=>[k,a[j]]))})},sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,group=(a,k)=>{const m=new Map;for(const x of a){let v=k(x);if(!m.has(v))m.set(v,[]);m.get(v).push(x)}return m},sig=x=>1/(1+Math.exp(-x)),check=(x,s)=>{if(!x)throw Error(s)};
const H=csv(hText).map(x=>({parent:+x.parent,species:x.species,H:+x.H})),models=csv(mText).map(r=>({...r,plant_fraction:+r.plant_fraction,alpha:+r.alpha,q_ref:+r.q_ref,bC:sum(["ARreported","PFreported","plant"].map(k=>+r[k+"_canopy"])),bP:sum(["ARreported","PFreported","plant"].map(k=>+r[k+"_profile"]))})),M=new Map(models.map(x=>[x.species,x])),P=csv(pText),PM=new Map(P.map(x=>[+x.parent,x])),S=JSON.parse(sText),env=S.refEnvironment,foods=csv(fText);
check(new Set(H.map(x=>x.parent+"|"+x.species)).size===H.length&&H.every(x=>M.has(x.species)&&x.H>0&&x.H<=1),"H rows");
check(M.size===models.length&&models.every(x=>Math.abs(sig(x.alpha)-x.q_ref)<1e-12),"species modes");
check(PM.size===491,"parent roster");
let parents=group(H,x=>x.parent),E=csv(eText).map(x=>Object.fromEntries(Object.entries(x).map(([k,v])=>[k,+v])));
function inHull(e){let a=S.hull;return a.every((p,i)=>{let q=a[(i+1)%a.length];return (q[0]-p[0])*(e.profile-p[1])-(q[1]-p[1])*(e.canopy-p[0])>=-1e-8})}
let cells=E.filter(inHull).map(e=>({...e,parent:e.parent_row*360+e.parent_col})).filter(e=>parents.has(e.parent)&&parents.get(e.parent).length>=2);
check(cells.length===18639&&new Set(cells.map(x=>x.row+"|"+x.col)).size===cells.length,"fine roster "+cells.length);
check(new Set(cells.map(x=>x.parent)).size===491,"fine parent roster");
let byParent=group(cells,x=>x.parent),replay=0,meanProfileError=0,inc=0;
function qs(e,m,shift=0){return sig(m.alpha+shift+m.bC*(e.canopy-env.canopy.mean)/env.canopy.sd+m.bP*(e.profile-env.profile.mean)/env.profile.sd)}
for(const [p,g] of byParent){let h=parents.get(p),m=PM.get(p);check(h.length===+m.n&&g.length===+m.fine_cells,"parent count "+p);inc+=h.length*g.length;let total=sum(h.map(x=>x.H));let up=mean(g.map(e=>sum(h.map(x=>x.H*qs(e,M.get(x.species))))/total));replay=Math.max(replay,Math.abs(up-+m.upper_mass));meanProfileError=Math.max(meanProfileError,Math.abs(mean(g.map(e=>e.profile))-(+m.profile)));}
check(replay<1e-9&&meanProfileError<1e-9&&inc===S.incidences,"source replay "+JSON.stringify({replay,meanProfileError,inc}));
const settings=[{id:"primary"},{id:"equal_H",equal:true},{id:"min1",min:1},{id:"plant_genus",genus:true},{id:"two_studies",refs:2},{id:"shift_minus1",shift:-1},{id:"shift_plus1",shift:1}];
let closure=0,commonError=0,nonneg=0,checks=0;
function arm(setting){
 let {min=3,refs=1,equal=false,genus=false,shift=0}=setting;
 let links=new Map;for(let r of foods){if(!M.has(r.species)||M.get(r.species).plant_fraction<.5||!r.food.trim()||!r.study.trim())continue;let f=genus?r.food.trim().split(/\s+/)[0]:r.food.trim(),k=r.species+"|"+f;if(!links.has(k))links.set(k,{species:r.species,food:f,studies:new Set});links.get(k).studies.add(r.study);}
 let spFoods=new Map;for(let r of links.values()){if(r.studies.size<refs)continue;if(!spFoods.has(r.species))spFoods.set(r.species,new Set);spFoods.get(r.species).add(r.food);}
 spFoods=new Map([...spFoods].filter(([s,f])=>f.size>=min));
 const rows=[],allParents=[],sourceSpecies=[...spFoods].map(([species,f])=>({species,foods:f.size})).sort((a,b)=>a.species.localeCompare(b.species));
 for(const [parent,g] of byParent){
  let h=parents.get(parent).filter(r=>spFoods.has(r.species));if(h.length<5)continue;
  let w=h.map(r=>equal?1:r.H),ms=h.map(r=>M.get(r.species)),q0=ms.map(m=>sig(m.alpha+shift));
  let fMap=new Map;for(let i=0;i<h.length;i++)for(let f of spFoods.get(h[i].species)){if(!fMap.has(f))fMap.set(f,[]);fMap.get(f).push(i)}
  let masks=new Map,pairWeights=new Map,shared=0;
  for(let ids of fMap.values()){if(ids.length<2)continue;shared++;let k=ids.join(",");if(!masks.has(k))masks.set(k,{ids,count:0});masks.get(k).count++;
   for(let i=0;i<ids.length;i++)for(let j=i+1;j<ids.length;j++){let a=ids[i],b=ids[j],key=a+"|"+b;pairWeights.set(key,(pairWeights.get(key)||0)+1)}}
  if(!shared)continue;
  let sets=[...masks.values()].map(a=>{let z=sum(a.ids.map(i=>w[i])),v=a.ids.map(i=>w[i]/z),c2=sum(v.map(x=>x*x));return {...a,v,c2,N2:1/c2}});
  let pairs=[];for(let i=0;i<h.length;i++)for(let j=i+1;j<h.length;j++)pairs.push({i,j,w:w[i]*w[j]*(pairWeights.get(i+"|"+j)||0)});
  let pairW=sum(pairs.map(x=>x.w));check(pairW>0,"resource pair weight");
  function calc(q){
   let r={N2:0,N3:0,loss:0,Nupper:0,Nlower:0,carrierN:0};
   for(let {ids,count,v,c2,N2} of sets){
    let m=0,cu=0,cl=0;
    for(let i=0;i<ids.length;i++){let u=v[i]*q[ids[i]],l=v[i]-u;m+=u;cu+=u*u;cl+=l*l}
    check(m>0&&m<1,"empty layer");
    let C3=cu/m+cl/(1-m),N3=1/C3,d=0;
    for(let i=0;i<ids.length;i++){let u=v[i]*q[ids[i]]/m,l=v[i]*(1-q[ids[i]])/(1-m);d+=m*(u-v[i])**2+(1-m)*(l-v[i])**2;}
    closure=Math.max(closure,Math.abs(C3-c2-d));nonneg=Math.max(nonneg,c2-C3);checks++;
    r.N2+=count*N2;r.N3+=count*N3;r.loss+=count*(1-N3/N2);r.Nupper+=count*m*m/cu;r.Nlower+=count*(1-m)**2/cl;r.carrierN+=count*ids.length;
   }
   for(let k of Object.keys(r))r[k]/=shared;
   let overlap=0,chance=0;for(let p of pairs){let a=q[p.i],b=q[p.j],K=a*b+(1-a)*(1-b);overlap+=p.w*K;chance+=K}
   r.same_layer=overlap/pairW;r.chance=chance/pairs.length;r.alignment=r.same_layer-r.chance;return r;
  }
  let reference=calc(q0),common=calc(ms.map(()=>.5));commonError=Math.max(commonError,Math.abs(common.loss),Math.abs(common.N2-common.N3),Math.abs(common.alignment));
  for(let e of g){let q=ms.map(m=>qs(e,m,shift)),r=calc(q);rows.push({row:e.row,col:e.col,parent,lat:e.lat,lon:e.lon,canopy:e.canopy,profile:e.profile,n:h.length,foods:fMap.size,shared_foods:shared,shared_fraction:shared/fMap.size,...r,loss_ref:reference.loss,loss_delta:r.loss-reference.loss,N3_ref:reference.N3,alignment_ref:reference.alignment,alignment_delta:r.alignment-reference.alignment});}
 }
 const keys=["n","foods","shared_foods","shared_fraction","carrierN","N2","N3","loss","Nupper","Nlower","loss_ref","loss_delta","N3_ref","same_layer","chance","alignment","alignment_ref","alignment_delta"];
 function summarize(rr){if(!rr.length)return {cells:0,parents:0,mean:null};let pp=[...group(rr,x=>x.parent).values()];return {cells:rr.length,parents:pp.length,mean:Object.fromEntries(keys.map(k=>[k,mean(pp.map(g=>mean(g.map(x=>x[k]))))])),fine_mean:Object.fromEntries(keys.map(k=>[k,mean(rr.map(x=>x[k]))]))}}
 let overall=summarize(rows),tall=summarize(rows.filter(x=>x.canopy>=env.canopy.mean)),short=summarize(rows.filter(x=>x.canopy<env.canopy.mean));
 let latitude=[["0–10",x=>Math.abs(x.lat)<10],["10–20",x=>Math.abs(x.lat)>=10&&Math.abs(x.lat)<20],[">=20",x=>Math.abs(x.lat)>=20]].map(([band,f])=>({band,...summarize(rows.filter(f))}));
 let parentRows=[...group(rows,x=>x.parent)].map(([parent,g])=>({parent,lat:mean(g.map(x=>x.lat)),lon:mean(g.map(x=>x.lon)),canopy:mean(g.map(x=>x.canopy)),cells:g.length,...Object.fromEntries(keys.map(k=>[k,mean(g.map(x=>x[k]))]))}));
 return {setting:{...setting,min,refs,equal,genus,shift},sourceSpecies,overall,tall,short,latitude,parentRows,rows};
}
const arms=settings.map(arm);
check(closure<1e-12&&nonneg<1e-12&&commonError<1e-12,"decomposition "+JSON.stringify({closure,nonneg,commonError}));
return {source:{parents:byParent.size,fine_cells:cells.length,incidences:inc,upper_mass_replay_max_error:replay,profile_replay_max_error:meanProfileError,food_records:foods.length},audit:{decomposition_checks:checks,closure_max:closure,negative_concentration_max:nonneg,common_q_max_error:commonError},arms};
}
const argv=process.argv.slice(2);if(argv.length!==7)throw Error('node run.cjs H.csv species.csv parents.csv summary.json environment.csv.gz links.csv new_output_dir');const hashes=["a6ea90ea7cad52eb83c233bbd9b41220f2217b1f","be1dbca89036a6d97804355fe274052a72928824","2f30a2b834d62ff4ae92b66b7622a79f38bcf6fe","e7fccbef9d4437509372a233d0ac8d29c1014668","97d0133b82bccb891dcffe4468f83765b949e7d3","276fd3222044ff06061a3ffb5734ddcc5529aff1"];const input=argv.slice(0,6).map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')!==hashes[i])throw Error('blob '+i);return (i===4?zlib.gunzipSync(b):b).toString('utf8')});const result=analyze(...input);fs.mkdirSync(argv[6],{recursive:false});fs.writeFileSync(path.join(argv[6],'RESULT.json'),JSON.stringify({...result,arms:result.arms.map(({rows,parentRows,...a})=>a)},null,2));for(const a of result.arms){for(const [label,rows] of [['cell',a.rows],['parent',a.parentRows]]){if(!rows.length)continue;const k=Object.keys(rows[0]);fs.writeFileSync(path.join(argv[6],a.setting.id+'_'+label+'.csv'),k.join(',')+'\n'+rows.map(r=>k.map(x=>r[x]).join(',')).join('\n')+'\n')}}
