// Read the archived raw positive food-network export and the existing vertical DB; no new data imputation.
const fs=require('node:fs'),path=require('node:path');
function b64(s){let acc=0,n=0,b=[];const a="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";for(const c of s){const v=a.indexOf(c);if(v<0)continue;acc=(acc<<6)|v;n+=6;if(n>=8){n-=8;b.push((acc>>n)&255)}}return Uint8Array.from(b)}

function inflate(src,size){let bit=0,out=new Uint8Array(size),p=0;const rd=n=>{let v=0;for(let i=0;i<n;i++,bit++){if(bit>=src.length*8)throw Error("end");v|=((src[bit>>3]>>(bit&7))&1)<<i}return v};function huff(ls){let count=Array(16).fill(0),next=Array(16).fill(0),m=new Map;for(let l of ls)if(l)count[l]++;let code=0;for(let l=1;l<=15;l++){code=(code+count[l-1])<<1;next[l]=code}ls.forEach((l,s)=>{if(!l)return;let c=next[l]++,r=0;for(let i=0;i<l;i++)r=(r<<1)|((c>>i)&1);m.set((1<<l)|r,s)});return ()=>{let c=0;for(let l=1;l<=15;l++){c|=rd(1)<<(l-1);let s=m.get((1<<l)|c);if(s!==undefined)return s}throw Error("huff")}}const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];let last;do{last=rd(1);let typ=rd(2);if(typ===0){bit=(bit+7)&~7;let n=rd(16),check=rd(16);if((n^check)!==65535)throw Error("stored");for(let i=0;i<n;i++)out[p++]=rd(8);continue}let lit,dist;if(typ===1){lit=huff(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));dist=huff(Array(32).fill(5))}else if(typ===2){let nl=rd(5)+257,nd=rd(5)+1,nc=rd(4)+4,order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15],cl=Array(19).fill(0);for(let i=0;i<nc;i++)cl[order[i]]=rd(3);let ch=huff(cl),ls=[];while(ls.length<nl+nd){let s=ch();if(s<=15)ls.push(s);else{let k=s===16?rd(2)+3:s===17?rd(3)+3:rd(7)+11;let val=s===16?ls.at(-1):0;while(k--)ls.push(val)}}if(ls.length!==nl+nd)throw Error("length");lit=huff(ls.slice(0,nl));dist=huff(ls.slice(nl))}else throw Error("type");while(true){let s=lit();if(s<256)out[p++]=s;else if(s===256)break;else{let i=s-257,n=lb[i]+rd(le[i]),d=dist(),back=db[d]+rd(de[d]);if(back>p||p+n>size)throw Error("distance");while(n--){out[p]=out[p-back];p++}}}}while(!last);if(p!==size)throw Error("size "+p+" "+size);return out}

function unzip(a){let v=new DataView(a.buffer),i=0,o={};while(i+4<=a.length&&v.getUint32(i,true)===0x04034b50){let method=v.getUint16(i+8,true),crc=v.getUint32(i+14,true),c=v.getUint32(i+18,true),u=v.getUint32(i+22,true),nl=v.getUint16(i+26,true),el=v.getUint16(i+28,true),name=String.fromCharCode(...a.slice(i+30,i+30+nl));if(c===4294967295){u=Number(v.getBigUint64(i+30+nl+4,true));c=Number(v.getBigUint64(i+30+nl+12,true))}let raw=a.slice(i+30+nl+el,i+30+nl+el+c),d=method===8?inflate(raw,u):raw;let z=0xffffffff;for(let b of d){z^=b;for(let j=0;j<8;j++)z=(z>>>1)^((z&1)?0xedb88320:0)}if(((z^0xffffffff)>>>0)!==crc)throw Error("CRC "+name);o[name]=d;i+=30+nl+el+c}return o}

function npy(a){let v=new DataView(a.buffer),n=v.getUint16(8,true),h=String.fromCharCode(...a.slice(10,10+n)),off=10+n;let d=h.match(/'descr':\s*'([^']+)'/)[1],shape=h.match(/'shape':\s*\(([^)]*)\)/)[1].split(",").map(x=>x.trim()).filter(Boolean).map(Number),N=shape.reduce((a,b)=>a*b,1);let get;if(d==="<f4")get=i=>v.getFloat32(off+4*i,true);else if(d==="<f8")get=i=>v.getFloat64(off+8*i,true);else if(d==="|b1"||d==="|u1")get=i=>v.getUint8(off+i);else if(d.startsWith("<U")){let w=+d.slice(2);get=i=>{let s="";for(let j=0;j<w;j++){let c=v.getUint32(off+4*(w*i+j),true);if(c)s+=String.fromCodePoint(c)}return s}}else throw Error("npy dtype "+d);return {d,shape,N,get}}


function zipGet(z,key,inflate){let v=new DataView(z.buffer),end=z.length-22;while(end>=0&&v.getUint32(end,true)!==0x06054b50)end--;let n=v.getUint16(end+10,true),o=v.getUint32(end+16,true);for(let i=0;i<n;i++){let nl=v.getUint16(o+28,true),el=v.getUint16(o+30,true),cl=v.getUint16(o+32,true),name=String.fromCharCode(...z.slice(o+46,o+46+nl));if(name===key){let sz=v.getUint32(o+20,true),len=v.getUint32(o+24,true),crc=v.getUint32(o+16,true),off=v.getUint32(o+42,true),method=v.getUint16(o+10,true);let p=off+30+v.getUint16(off+26,true)+v.getUint16(off+28,true),a=method===8?inflate(z.slice(p,p+sz),len):z.slice(p,p+sz);let t=0xffffffff;for(let x of a){t^=x;for(let j=0;j<8;j++)t=(t>>>1)^((t&1)?0xedb88320:0)}if((~t>>>0)!==crc)throw Error("CRC");let s="";for(let i=0;i<a.length;i+=16000)s+=String.fromCharCode(...a.slice(i,i+16000));return s}o+=46+nl+el+cl}throw Error("missing "+key)}
function csv(s){let a=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else v+=c}else if(c==='"'&&!v)q=true;else if(c===","){r.push(v);v=""}else if(c==="\n"){r.push(v.replace(/\r$/,""));if(r.some(Boolean))a.push(r);r=[];v=""}else v+=c}if(v||r.length){r.push(v.replace(/\r$/,""));a.push(r)}let h=a.shift();return a.map(r=>{if(r.length!==h.length)throw Error("CSV width "+r.length+" "+h.length);return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
function analyze(t,prov,b64,inflate,unzip,npy,zipGet,csv){
 const fin=Number.isFinite,num=x=>x!==""&&x!=null&&fin(+x)?+x:null,sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,group=(a,f)=>{let m=new Map();for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},map=(a,k)=>new Map(a.map(x=>[x[k],x])),avg=(a,k)=>mean(a.map(x=>x[k]).filter(fin)),norm=x=>x.toLowerCase().trim().replace(/\s+/g,"_"),pkey=(a,b)=>[a,b].sort().join("|");
 const z=b64(t[0]),raw=csv(zipGet(z,"source/net_long_whole_original_exact_bat_positive.csv",inflate)),geo=map(csv(zipGet(z,"geography/whole_original_bat_network_geography.csv",inflate)),"net.id"),ledger=map(csv(zipGet(z,"provenance/study_admission_status.csv",inflate)),"study_id");
 if(raw.length!==2091)throw Error("raw count");
 const [pf,dt,ct,sites,traits,salto,prey]=t.slice(2,9).map(csv),dtm=map(dt,"species"),ctm=map(ct,"species"),site=map(sites,"forest"),trm=map(traits,"species"),capture=pf.filter(x=>x.method==="capture");
 const tree=unzip(b64(t[9])),nn=npy(tree["names.npy"]),aa=npy(tree["ages_ma.npy"]),N=nn.N,si=new Map(Array.from({length:N},(_,i)=>[nn.get(i),i])),age=(a,b)=>si.has(a)&&si.has(b)?mean(Array.from({length:aa.shape[0]},(_,k)=>aa.get(k*N*N+si.get(a)*N+si.get(b)))):null;
 const capPairs=group(capture,x=>x.pair),capSpecies=new Set(capture.flatMap(x=>x.pair.split("|")));
 const strat=s=>{let x=dtm.get(s);return x?[x.foraging_stratum,x.dphy_plant,x.dphy_vertebrate,x.dphy_invertebrate].join("|"):null},plant=s=>num(dtm.get(s)?.dphy_plant),bothPlant=(a,b)=>plant(a)!==null&&plant(b)!==null&&plant(a)>=50&&plant(b)>=50;
 const jacc=(a,b)=>{let shared=[...a].filter(x=>b.has(x)).length;return{shared,j:shared/(a.size+b.size-shared)}};
 const allSets=group(raw,x=>x["net.id"]),networkPairs=[],networkSpecies=[],allLinks=[],studyKeys=new Map();
 for(let [net,g] of allSets){let gg=g[0],ge=geo.get(net),st=ledger.get(gg["study.id"]),study=st?.citation_identity_key||gg["study.id"];if(!studyKeys.has(study))studyKeys.set(study,new Set());studyKeys.get(study).add(gg["study.id"]);
 let sps=[...group(g,x=>norm(x.bat))].map(([s,rows])=>{let foods=new Set(rows.map(x=>x["plant.accepted.species"].trim()).filter(Boolean)),genera=new Set(rows.map(x=>x["plant.genus"].trim().toLowerCase()).filter(Boolean)),family=new Set(rows.map(x=>x["plant.family"].trim().toLowerCase()).filter(Boolean));return {s,foods,genera,family}});
 let meta={net,study,study_id:gg["study.id"],country:gg.locality,lat:num(gg.latitude),lon:num(gg.longitude),area:ge?.area??"",broad:ge?.group??"",admission:st?.admission_status??"not_in_fixed_S1_ledger"};
 for(let x of sps){networkSpecies.push({...meta,species:x.s,foods:x.foods.size,genera:x.genera.size,families:x.family.size,matched_capture:capSpecies.has(x.s)});for(let food of x.foods)allLinks.push({net,study,species:x.s,food})}
 sps=sps.filter(x=>capSpecies.has(x.s)).sort((a,b)=>a.s.localeCompare(b.s));
 for(let i=0;i<sps.length;i++)for(let j=i+1;j<sps.length;j++){let a=sps[i],b=sps[j],k=pkey(a.s,b.s);if(!capPairs.has(k)||a.foods.size===0||b.foods.size===0)continue;let sp=jacc(a.foods,b.foods),gn=jacc(a.genera,b.genera),fa=jacc(a.family,b.family);networkPairs.push({...meta,pair:k,a:a.s,b:b.s,n_a:a.foods.size,n_b:b.foods.size,shared_species:sp.shared,J_species:sp.j,J_genus:gn.j,J_family:fa.j,same_genus:a.s.split("_")[0]===b.s.split("_")[0],same_strategy:strat(a.s)!==null&&strat(a.s)===strat(b.s),both_plant:bothPlant(a.s,b.s)})}
 }
 const stdDist=(a,b,col)=>{let x=num(ctm.get(a)?.[col]),y=num(ctm.get(b)?.[col]);return x>0&&y>0?Math.abs(Math.log(x/y)):null};
 const netByPair=group(networkPairs,x=>x.pair),pairRows=[],pairsForest=[],countryMap={Amana:"Brazil",BDFFP:"Brazil",Caparu:"Colombia",Catuaba:"Brazil",Guacharacal:"Colombia",Madre_Selva:"Peru",Mocoa:"Colombia",Paracou:"French Guiana",Paranapiacaba:"Brazil",Pinkaiti:"Brazil",RioDoce:"Brazil",Rio_Itaya:"Peru",SaltoMorato:"Brazil"};
 function distance(lat1,lon1,lat2,lon2){if(![lat1,lon1,lat2,lon2].every(fin))return null;let r=Math.PI/180,a=Math.sin((lat2-lat1)*r/2)**2+Math.cos(lat1*r)*Math.cos(lat2*r)*Math.sin((lon2-lon1)*r/2)**2;return 6371*2*Math.asin(Math.sqrt(Math.min(1,a)))}
 function collapse(g){let studies=[...group(g,x=>x.study).values()].map(v=>({J_species:avg(v,"J_species"),J_genus:avg(v,"J_genus"),J_family:avg(v,"J_family")}));return {n:studies.length,sp:avg(studies,"J_species"),gn:avg(studies,"J_genus"),fa:avg(studies,"J_family"),sd:studies.length>1?Math.sqrt(mean(studies.map(x=>(x.J_species-avg(studies,"J_species"))**2))):null}}
 for(let [pair,g] of netByPair){let p=capPairs.get(pair),[a,b]=pair.split("|"),r=collapse(g),r3=collapse(g.filter(x=>Math.min(x.n_a,x.n_b)>=3));let heights=p.map(x=>+x.gap);let row={pair,a,b,networks:g.length,studies:r.n,J_species:r.sp,J_genus:r.gn,J_family:r.fa,J_species_sd:r.sd,networks_min3:g.filter(x=>Math.min(x.n_a,x.n_b)>=3).length,studies_min3:r3.n,J_species_min3:r3.sp,J_genus_min3:r3.gn,forests:p.length,gap:mean(heights),min_gap:Math.min(...heights),max_gap:Math.max(...heights),reversal:p.some(x=>+x.delta>0)&&p.some(x=>+x.delta<0),D:+p[0].D,same_genus:g[0].same_genus,same_strategy:g[0].same_strategy,both_plant:g[0].both_plant,plant_gap:plant(a)!==null&&plant(b)!==null?Math.abs(plant(a)-plant(b))/100:null,AR_gap:stdDist(a,b,"aspect.ratio"),PF_gap:stdDist(a,b,"peak.f"),age:age(a,b)};
 pairRows.push(row);
 for(let f of p){let s=site.get(f.forest);if(!s)continue;let same=g.filter(x=>x.country===countryMap[f.forest]),other=g.filter(x=>x.country!==countryMap[f.forest]),dist=g.map(x=>({...x,km:distance(+s.lat,+s.lon,x.lat,x.lon)})).filter(x=>fin(x.km)).sort((a,b)=>a.km-b.km),near=dist.filter(x=>x.km<=500),far=dist.filter(x=>x.km>500),m=collapse(same),o=collapse(other),n=collapse(near),ff=collapse(far);pairsForest.push({pair,forest:f.forest,country:countryMap[f.forest],gap:+f.gap,delta:+f.delta,canopy:+s.canopy,nearest_km:dist[0]?.km??null,same_country_studies:m.n,J_same_country:m.sp,J_genus_same_country:m.gn,other_country_studies:o.n,J_other_country:o.sp,near_studies:n.n,J_near:n.sp,far_studies:ff.n,J_far:ff.sp,both_plant:row.both_plant,same_genus:row.same_genus,same_strategy:row.same_strategy})}
 }
 const rank=a=>{let z=a.map((v,i)=>[v,i]).sort((a,b)=>a[0]-b[0]),r=[];for(let i=0;i<z.length;){let j=i+1;while(j<z.length&&z[j][0]===z[i][0])j++;for(let k=i;k<j;k++)r[z[k][1]]=(i+j-1)/2;i=j}return r},cov=(a,b)=>{let x=mean(a),y=mean(b);return mean(a.map((v,i)=>(v-x)*(b[i]-y)))},cor=(a,b)=>{let v=Math.sqrt(cov(a,a)*cov(b,b));return v>0?cov(a,b)/v:null};
 function rho(g,x,y){let a=g.filter(r=>fin(r[x])&&fin(r[y]));return{n:a.length,rho:a.length>=3?cor(rank(a.map(r=>r[x])),rank(a.map(r=>r[y]))):null}}
 function stat(g,j="J_species"){let a=g.filter(x=>fin(x[j]));let b=a.filter(x=>x[j]>=.5),l=a.filter(x=>x[j]<=.1);return{pairs:a.length,species:new Set(a.flatMap(x=>x.pair.split("|"))).size,J:avg(a,j),gap:avg(a,"gap"),zero_share:a.length?a.filter(x=>x[j]===0).length/a.length:null,rho:rho(a,j,"gap"),genus_rho:rho(a,"J_genus","gap"),high_overlap:b.length,high_overlap_gap:avg(b,"gap"),high_overlap_large:b.length?b.filter(x=>x.gap>=.3).length/b.length:null,low_overlap:l.length,low_overlap_gap:avg(l,"gap"),AR:rho(a,"AR_gap","gap"),PF:rho(a,"PF_gap","gap"),age:rho(a,"age","gap")}}
 const rows=pairRows.filter(x=>x.both_plant),repeated=rows.filter(x=>x.studies>=2&&x.forests>=2),strong=rows.filter(x=>x.studies_min3>=1),same=rows.filter(x=>x.same_strategy),sameGenus=rows.filter(x=>x.same_genus);
 const models=[];
 function fit(g,keys,y){g=g.filter(x=>fin(x[y])&&keys.every(k=>fin(x[k])));if(g.length<keys.length+3)return null;let cols=[Array(g.length).fill(1),...keys.map(k=>{let a=g.map(x=>x[k]),m=mean(a),sd=Math.sqrt(cov(a,a));return a.map(x=>sd>0?(x-m)/sd:0)})],resp=g.map(x=>x[y]),p=cols.length,A=cols.map((a,i)=>[...cols.map(b=>sum(a.map((x,j)=>x*b[j]))),sum(a.map((x,j)=>x*resp[j]))]);for(let i=0;i<p;i++){let j=i;for(let k=i+1;k<p;k++)if(Math.abs(A[k][i])>Math.abs(A[j][i]))j=k;[A[i],A[j]]=[A[j],A[i]];if(Math.abs(A[i][i])<1e-10)return null;let d=A[i][i];for(let k=i;k<=p;k++)A[i][k]/=d;for(let j=0;j<p;j++)if(i!==j){let d=A[j][i];for(let k=i;k<=p;k++)A[j][k]-=d*A[i][k]}}return{n:g.length,coeff:Object.fromEntries(["intercept",...keys].map((k,i)=>[k,A[i][p]]))}}
 const complete=rows.filter(x=>["J_species","AR_gap","PF_gap","age","plant_gap","gap"].every(k=>fin(x[k])));for(let keys of [["J_species"],["AR_gap","PF_gap","age","plant_gap"],["J_species","AR_gap","PF_gap","age","plant_gap"]])models.push(fit(complete,keys,"gap"));
 const geoMatched=pairsForest.filter(x=>x.both_plant&&x.same_country_studies>0),geoPaired=geoMatched.filter(x=>x.other_country_studies>0),geoNear=pairsForest.filter(x=>x.both_plant&&x.near_studies>0&&x.far_studies>0);
 const pairEqual=(g,keys)=>[...group(g,x=>x.pair).values()].map(v=>({pair:v[0].pair,...Object.fromEntries(keys.map(k=>[k,avg(v,k)]))}));
 function geoRead(g,k1,k2){let q=pairEqual(g,["gap",k1,k2]);return {rows:g.length,pairs:q.length,forests:new Set(g.map(x=>x.forest)).size,local_mean:avg(q,k1),remote_mean:avg(q,k2),local_rho:rho(q,k1,"gap"),remote_rho:rho(q,k2,"gap"),mean_gap:avg(q,"gap")}}
 // Same-location Salto evidence kept separate, counts within the original campaign.
 let sal=[];const sk=Object.keys(salto[0]).filter(x=>x!=="plant_type");for(let i=0;i<sk.length;i++)for(let j=i+1;j<sk.length;j++){let a=sk[i],b=sk[j],k=pkey(a,b),f=capture.find(x=>x.pair===k&&x.forest==="SaltoMorato");if(!f)continue;let A=new Set(salto.filter(x=>+x[a]>0).map(x=>x.plant_type)),B=new Set(salto.filter(x=>+x[b]>0).map(x=>x.plant_type));if(!A.size||!B.size)continue;let j0=jacc(A,B),ntA=sum(salto.map(x=>+x[a])),ntB=sum(salto.map(x=>+x[b])),O=sum(salto.map(x=>Math.min(+x[a]/ntA,+x[b]/ntB)));sal.push({pair:k,n_a:A.size,n_b:B.size,J_species:j0.j,weighted_overlap:O,gap:+f.gap})}
 const cases=rows.filter(x=>x.J_species>=.3&&x.studies>=2&&x.forests>=2).sort((a,b)=>b.gap-a.gap).slice(0,8);
 const res={provenance:prov,rawRows:raw.length,rawBatSpecies:new Set(raw.map(x=>norm(x.bat))).size,rawNetworks:allSets.size,rawStudies:new Set(raw.map(x=>x["study.id"])).size,networkPairRows:networkPairs.length,matchedPairs:pairRows.length,matchedSpecies:new Set(pairRows.flatMap(x=>x.pair.split("|"))).size,matchedNetworks:new Set(networkPairs.map(x=>x.net)).size,matchedStudies:new Set(networkPairs.map(x=>x.study)).size,all:stat(pairRows),plant:stat(rows),plant_repeated:stat(repeated),plant_min3:stat(strong,"J_species_min3"),plant_same_strategy:stat(same),plant_same_genus:stat(sameGenus),matched_models:models,geo_same_country:geoRead(geoMatched,"J_same_country","J_other_country"),geo_matched_both:geoRead(geoPaired,"J_same_country","J_other_country"),geo_near_far:geoRead(geoNear,"J_near","J_far"),same_network_coverage:{rows:networkPairs.length,study_keys:new Set(networkPairs.map(x=>x.study)).size,localities:new Set(networkPairs.map(x=>x.net)).size},salto:{pairs:sal.length,rho:rho(sal,"J_species","gap"),weighted:rho(sal,"weighted_overlap","gap")},prey:{rows:prey.length,with_vertical:prey.filter(x=>x.forest&&x.observed_gap!=="").length},examples:cases};
 return {summary:res,pairRows,networkPairs,networkSpecies,allLinks,pairsForest,sal,prey};
}
function csvout(a){let h=[...new Set(a.flatMap(x=>Object.keys(x)))];const esc=v=>v==null?"":/[",\r\n]/.test(String(v))?'"'+String(v).replace(/"/g,'""')+'"':String(v);return h.join(",")+"\n"+a.map(x=>h.map(k=>esc(x[k])).join(",")).join("\n")+"\n"}
const prov=[
  {
    "ref": "analysis/resource-identity-resolution-20261206",
    "path": "prospective/macro_layered_sdm/results/b65a/verified_exports.zip",
    "encoding": "base64",
    "blob": "40822f91c9cc0fbb678669ab2075a33d939be913"
  },
  {
    "ref": "ab1f3198202f7b0a0494bf9931833ed1c29dffb5",
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/height_sdm/v2_pr104_potential_replay.cjs",
    "blob": "923902c008e635c124182ab2edfc986dc75db0c5"
  },
  {
    "ref": "ab1f3198202f7b0a0494bf9931833ed1c29dffb5",
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/ecological_niche_atlas/pair_forest_profiles.csv",
    "blob": "afc9e0d65807f3f5c4cff30196ea9c068c59727f"
  },
  {
    "ref": "ab1f3198202f7b0a0494bf9931833ed1c29dffb5",
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/global_strategy_layers/observed_species_strategy.csv",
    "blob": "cd6ff6b0c3bddb43e74635995e8fe47d1da34c0c"
  },
  {
    "ref": "ab1f3198202f7b0a0494bf9931833ed1c29dffb5",
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/pair_rank/vegetation/reported_traits.csv",
    "blob": "8a3a615e08a42f15df6baf319bd5393d13d801fa"
  },
  {
    "ref": "ab1f3198202f7b0a0494bf9931833ed1c29dffb5",
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/sdm_forest_inputs.csv",
    "blob": "b896c98dd12d178db2e20c13fd8c50f629b41c43"
  },
  {
    "ref": "ab1f3198202f7b0a0494bf9931833ed1c29dffb5",
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/traits.csv",
    "blob": "4918c802c8eced5472e6e6bf791ee597abd6973f"
  },
  {
    "ref": "ab1f3198202f7b0a0494bf9931833ed1c29dffb5",
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/other_axes/salto_food_types.csv",
    "blob": "3a77d60c23c811aab850e714f889683b21aba90f"
  },
  {
    "ref": "ab1f3198202f7b0a0494bf9931833ed1c29dffb5",
    "path": "prospective/macro_community_fd/wing_call_transfer/resource_climate_layers/documented_prey_pairs.csv",
    "blob": "49a2c4e8c1b0e555e349a34099c777c12929b130"
  },
  {
    "ref": "ab1f3198202f7b0a0494bf9931833ed1c29dffb5",
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/node_ages.npz",
    "encoding": "base64",
    "blob": "f94a6f2547711512d8191e69861d331936bfc12a"
  }
];
// Supply B65A verified_exports.zip as the first CLI argument, from the exact pinned sibling branch.
const root=path.resolve(__dirname,'../..'),t=prov.map((p,i)=>i===0?fs.readFileSync(process.argv[2]).toString('base64'):p.encoding==='base64'?fs.readFileSync(path.join(root,p.path.replace(/^.*functional_layer_manuscript\//,''))).toString('base64'):fs.readFileSync(path.resolve(root,p.path.startsWith('prospective/macro_community_fd/wing_call_transfer/resource_climate_layers/')?'../resource_climate_layers/'+path.basename(p.path):p.path.replace(/^.*functional_layer_manuscript\//,'')),'utf8'));
const r=analyze(t,prov,b64,inflate,unzip,npy,zipGet,csv);fs.writeFileSync(path.join(__dirname,'summary.json'),JSON.stringify(r.summary,null,2)+'\n');for(let [k,n] of Object.entries({pairRows:'cross_context_pairs.csv',networkPairs:'food_network_pairs.csv',networkSpecies:'food_network_species.csv',allLinks:'documented_food_links.csv',pairsForest:'forest_resource_geography.csv',sal:'salto_same_campaign_pairs.csv',prey:'prey_support.csv'}))fs.writeFileSync(path.join(__dirname,n),csvout(r[k]));
