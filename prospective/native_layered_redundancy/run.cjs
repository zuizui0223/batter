const fs=require('fs'),crypto=require('crypto'),zlib=require('zlib'),path=require('path');
function analyze(hText,mText,pText,sText,eText,compactText){
const csv=s=>{let [h,...r]=s.trim().split(/\r?\n/).map(x=>x.split(","));return r.map((a,i)=>{if(a.length!==h.length)throw Error("CSV width "+i);return Object.fromEntries(h.map((k,j)=>[k,a[j]]))})},sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,group=(a,k)=>{const m=new Map;for(const x of a){let v=k(x);if(!m.has(v))m.set(v,[]);m.get(v).push(x)}return m},sig=x=>1/(1+Math.exp(-x)),check=(x,s)=>{if(!x)throw Error(s)};
const H=csv(hText).map(x=>({parent:+x.parent,species:x.species,H:+x.H})),models=csv(mText).map(r=>({...r,plant_fraction:+r.plant_fraction,alpha:+r.alpha,q_ref:+r.q_ref,bC:sum(["ARreported","PFreported","plant"].map(k=>+r[k+"_canopy"])),bP:sum(["ARreported","PFreported","plant"].map(k=>+r[k+"_profile"]))})),M=new Map(models.map(x=>[x.species,x])),P=csv(pText),PM=new Map(P.map(x=>[+x.parent,x])),S=JSON.parse(sText),env=S.refEnvironment,D=JSON.parse(compactText),AP=new Map(D.parents),plants=D.plants;
check(D.parents.length===491&&AP.size===491&&D.areas.length===13&&plants.length===176&&new Set(plants.map(p=>p[0])).size===176&&plants.every(p=>(p[1]&p[2])===p[1])&&[...AP.keys()].every(p=>PM.has(p)),"compact source support");
check(H.length===10563&&new Set(H.map(x=>x.parent+"|"+x.species)).size===H.length&&H.every(x=>M.has(x.species)&&x.H>0&&x.H<=1),"H rows");
check(M.size===models.length&&models.every(x=>Math.abs(sig(x.alpha)-x.q_ref)<1e-12),"species modes");
let parents=group(H,x=>x.parent),E=csv(eText).map(x=>Object.fromEntries(Object.entries(x).map(([k,v])=>[k,+v])));
function inHull(e){let a=S.hull;return a.every((p,i)=>{let q=a[(i+1)%a.length];return (q[0]-p[0])*(e.profile-p[1])-(q[1]-p[1])*(e.canopy-p[0])>=-1e-8})}
let cells=E.filter(inHull).map(e=>({...e,parent:e.parent_row*360+e.parent_col})).filter(e=>parents.has(e.parent)&&parents.get(e.parent).length>=2);
check(cells.length===18639&&new Set(cells.map(x=>x.row+"|"+x.col)).size===cells.length,"fine roster "+cells.length);
let byParent=group(cells,x=>x.parent),replay=0,inc=0;
function qs(e,m,shift=0){return sig(m.alpha+shift+m.bC*(e.canopy-env.canopy.mean)/env.canopy.sd+m.bP*(e.profile-env.profile.mean)/env.profile.sd)}
for(const [p,g] of byParent){let h=parents.get(p),m=PM.get(p);check(h.length===+m.n&&g.length===+m.fine_cells,"parent count "+p);inc+=h.length*g.length;let total=sum(h.map(x=>x.H));let up=mean(g.map(e=>sum(h.map(x=>x.H*qs(e,M.get(x.species))))/total));replay=Math.max(replay,Math.abs(up-+m.upper_mass));}
check(byParent.size===491&&replay<1e-9&&inc===412987,"source replay "+JSON.stringify({replay,inc}));
let closure=0,binClosure=0,inventoryClosure=0,checks=0,binChecks=0;
const settings=[{id:"primary"},{id:"equal_H",equal:true},{id:"min1_no_coverage",min:1,cov:0},{id:"min3_no_coverage",cov:0},{id:"two_refs",refs:2},{id:"shift_minus1",shift:-1},{id:"shift_plus1",shift:1}];
function arm(setting){
 let {min=3,cov=.8,refs=1,equal=false,shift=0}=setting;
 let diet=new Map();for(const [s,original,matched,ff] of D.species){if(!M.has(s)||M.get(s).plant_fraction<.5||!original||matched/original+1e-12<cov)continue;let f=ff.filter(([i,r])=>r>=refs).map(x=>x[0]);check(new Set(f).size===f.length&&f.every(i=>i>=0&&i<plants.length),"diet keys");if(f.length>=min)diet.set(s,{f,original,matched});}
 let rows=[],parentRows=[],attrition={unmatched_area:0,low_species:0,no_shared:0},supportSpecies=[...diet].map(([species,x])=>({species,foods:x.f.length,matched:x.matched,original:x.original}));
 for(const [p,g] of byParent){let area=AP.get(p);if(area<0){attrition.unmatched_area++;continue}let h=parents.get(p).filter(x=>diet.has(x.species));if(h.length<5){attrition.low_species++;continue}let bit=1<<area,ms=h.map(r=>M.get(r.species)),w=h.map(r=>equal?1:r.H),q0=ms.map(m=>sig(m.alpha+shift));
 let fMap=new Map;for(let i=0;i<h.length;i++)for(let f of diet.get(h[i].species).f){if(!fMap.has(f))fMap.set(f,[]);fMap.get(f).push(i)}
 let masks=new Map;
 for(const [f,ids] of fMap){let k=ids.join(",");if(!masks.has(k))masks.set(k,{ids,counts:[0,0,0]});let c=masks.get(k).counts;c[0]++;if(plants[f][1]&bit)c[1]++;if(plants[f][2]&bit)c[2]++;}
 const sets=[...masks.values()].map(r=>{let z=sum(r.ids.map(i=>w[i])),v=r.ids.map(i=>w[i]/z),c2=sum(v.map(x=>x*x));return {...r,v,c2,N2:1/c2}});
 let counts=[0,1,2].map(k=>({F:sum(sets.map(s=>s.counts[k])),S:sum(sets.filter(s=>s.ids.length>=2).map(s=>s.counts[k]))}));
 if(!counts[0].S||!counts[1].S){attrition.no_shared++;continue}
 check(counts[1].F<=counts[2].F&&counts[2].F<=counts[0].F&&counts[1].S<=counts[2].S&&counts[2].S<=counts[0].S,"native subset");
 function calc(q){
   let acc=counts.map(x=>({...x,sum2:0,sum3:0,sumLoss:0,shared2:0,shared3:0,sharedLoss:0,bins:new Map()}));
   for(const s of sets){let m=0,cu=0,cl=0;for(let j=0;j<s.ids.length;j++){let u=s.v[j]*q[s.ids[j]],l=s.v[j]-u;m+=u;cu+=u*u;cl+=l*l}
    check(m>0&&m<1,"empty layer");let C3=cu/m+cl/(1-m),N3=1/C3,L=1-N3/s.N2,d=0;
    for(let j=0;j<s.ids.length;j++){let u=s.v[j]*q[s.ids[j]]/m,l=s.v[j]*(1-q[s.ids[j]])/(1-m);d+=m*(u-s.v[j])**2+(1-m)*(l-s.v[j])**2}
    closure=Math.max(closure,Math.abs(C3-s.c2-d));check(C3>=s.c2-1e-12,"negative loss");checks++;
    for(let k=0;k<3;k++){let n=s.counts[k];if(!n)continue;let a=acc[k];a.sum2+=n*s.N2;a.sum3+=n*N3;a.sumLoss+=n*L;if(s.ids.length>=2){a.shared2+=n*s.N2;a.shared3+=n*N3;a.sharedLoss+=n*L;let b=a.bins.get(s.ids.length)||{n:0,L:0};b.n+=n;b.L+=n*L;a.bins.set(s.ids.length,b);}}
   }
   for(let a of acc){a.N2=a.sum2/a.F;a.N3=a.sum3/a.F;a.loss=a.sumLoss/a.F;a.N2shared=a.shared2/a.S;a.N3shared=a.shared3/a.S;a.lossShared=a.sharedLoss/a.S;a.sharedFraction=a.S/a.F;}
   return acc;
 }
 let fixed=calc(q0),o=[];
 for(let e of g){let acc=calc(ms.map(m=>qs(e,m,shift))),[G,N,C]=acc;
 let z={parent:p,area:D.areas[area],lat:e.lat,lon:e.lon,canopy:e.canopy,profile:e.profile,n:h.length};
 for(const [k,a] of [["global",G],["native",N],["current",C]])for(let v of ["F","S","sharedFraction","N2","N3","loss","N2shared","N3shared","lossShared","sum2","sum3"])z[k+"_"+v]=a[v];
 for(const [k,a] of [["native",N],["current",C]]){
 z[k+"_retained_foods"]=a.F/G.F;z[k+"_retained_shared"]=a.S/G.S;
 z[k+"_delta_loss_shared"]=a.lossShared-G.lossShared;let compose=0,within=0;
 for(const [j,b] of G.bins){let gMean=b.L/b.n,n=a.bins.get(j),pG=b.n/G.S,pN=n?n.n/a.S:0;compose+=(pN-pG)*gMean;if(n)within+=pN*(n.L/n.n-gMean);}
 binClosure=Math.max(binClosure,Math.abs(compose+within-z[k+"_delta_loss_shared"]));binChecks++;
 z[k+"_bin_composition"]=compose;z[k+"_within_bin"]=within;
 z[k+"_inventory_geog_loss"]=1-a.sum2/G.sum2;z[k+"_inventory_layer_loss"]=1-a.sum3/a.sum2;z[k+"_inventory_combined_loss"]=1-a.sum3/G.sum2;
 z[k+"_inventory_layer_increment"]=(a.sum2-a.sum3)/G.sum2;
 z[k+"_inventory_interaction"]=(a.sum2-a.sum3)-(G.sum2-G.sum3);
 inventoryClosure=Math.max(inventoryClosure,Math.abs(z[k+"_inventory_geog_loss"]+z[k+"_inventory_layer_increment"]-z[k+"_inventory_combined_loss"]));
 }
 z.native_loss_ref=fixed[1].lossShared;z.native_context_delta=N.lossShared-fixed[1].lossShared;
 rows.push(z);o.push(z);}
 let keys=Object.keys(o[0]).filter(k=>!["parent","area","lat","lon"].includes(k));parentRows.push({parent:p,area:D.areas[area],lat:mean(o.map(x=>x.lat)),lon:mean(o.map(x=>x.lon)),cells:o.length,...Object.fromEntries(keys.map(k=>[k,mean(o.map(x=>x[k]))]))});
 }
 const keys=parentRows.length?Object.keys(parentRows[0]).filter(k=>!["parent","area","lat","lon","cells"].includes(k)):[];
 const summ=(rr,kk=keys)=>Object.fromEntries(kk.map(k=>[k,mean(rr.map(x=>x[k]))]));
 let areas=[...group(parentRows,x=>x.area)].map(([area,g])=>({area,parents:g.length,cells:sum(g.map(x=>x.cells)),mean:summ(g)}));
 const loo=areas.map(x=>({omit:x.area,parents:parentRows.filter(p=>p.area!==x.area).length,mean:summ(parentRows.filter(p=>p.area!==x.area),["native_retained_foods","native_retained_shared","native_delta_loss_shared","native_bin_composition","native_within_bin","native_inventory_combined_loss"])}));
 return {setting:{...setting,min,cov,refs,equal,shift},supportSpecies,attrition,parents:parentRows.length,cells:rows.length,areaCount:areas.length,mean:summ(parentRows),fine_mean:summ(rows),area_equal_mean:summ(areas.map(x=>x.mean)),areas,loo,parentRows};
}
const arms=settings.map(arm);check(closure<1e-12&&binClosure<1e-12&&inventoryClosure<1e-12,"closure");
return {source:{parents:byParent.size,matched_parent_areas:[...AP.values()].filter(x=>x>=0).length,unmatched_parent_ids:[...AP].filter(x=>x[1]<0).map(x=>x[0]),fine_cells:cells.length,incidences:inc,upper_mass_replay_max_error:replay,plant_ids:plants.length,area_codes:D.areas},audit:{concentration_checks:checks,concentration_closure:closure,composition_checks:binChecks,composition_closure:binClosure,inventory_closure:inventoryClosure},arms};
}
const argv=process.argv.slice(2);if(argv.length!==7)throw Error('node run.cjs H.csv species.csv parents.csv summary.json environment.csv.gz input.b64 new_output_dir');const hashes=["a6ea90ea7cad52eb83c233bbd9b41220f2217b1f","be1dbca89036a6d97804355fe274052a72928824","2f30a2b834d62ff4ae92b66b7622a79f38bcf6fe","e7fccbef9d4437509372a233d0ac8d29c1014668","97d0133b82bccb891dcffe4468f83765b949e7d3"];const input=argv.slice(0,5).map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')!==hashes[i])throw Error('blob '+i);return (i===4?zlib.gunzipSync(b):b).toString('utf8')});const compact=zlib.gunzipSync(Buffer.from(fs.readFileSync(argv[5],'utf8'),'base64'));if(crypto.createHash('sha256').update(compact).digest('hex')!=='22f9d5a1b53bb8338198421a2f6d1b5071759f2a649c75e411ba467a57350541')throw Error('compact hash');const result=analyze(...input,compact.toString('utf8'));fs.mkdirSync(argv[6],{recursive:false});fs.writeFileSync(path.join(argv[6],'RESULT.json'),JSON.stringify({...result,arms:result.arms.map(({parentRows,...a})=>a)},null,2));for(const a of result.arms){if(!a.parentRows.length)continue;const k=Object.keys(a.parentRows[0]);fs.writeFileSync(path.join(argv[6],a.setting.id+'_parents.csv'),k.join(',')+'\n'+a.parentRows.map(r=>k.map(x=>r[x]).join(',')).join('\n')+'\n')}
