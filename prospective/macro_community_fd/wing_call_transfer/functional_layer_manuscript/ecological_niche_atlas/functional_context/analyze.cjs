const fs=require('node:fs'),path=require('node:path');
function b64(s){let acc=0,n=0,b=[];const a="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";for(const c of s){const v=a.indexOf(c);if(v<0)continue;acc=(acc<<6)|v;n+=6;if(n>=8){n-=8;b.push((acc>>n)&255)}}return Uint8Array.from(b)}

function inflate(src,size){let bit=0,out=new Uint8Array(size),p=0;const rd=n=>{let v=0;for(let i=0;i<n;i++,bit++){if(bit>=src.length*8)throw Error("end");v|=((src[bit>>3]>>(bit&7))&1)<<i}return v};function huff(ls){let count=Array(16).fill(0),next=Array(16).fill(0),m=new Map;for(let l of ls)if(l)count[l]++;let code=0;for(let l=1;l<=15;l++){code=(code+count[l-1])<<1;next[l]=code}ls.forEach((l,s)=>{if(!l)return;let c=next[l]++,r=0;for(let i=0;i<l;i++)r=(r<<1)|((c>>i)&1);m.set((1<<l)|r,s)});return ()=>{let c=0;for(let l=1;l<=15;l++){c|=rd(1)<<(l-1);let s=m.get((1<<l)|c);if(s!==undefined)return s}throw Error("huff")}}const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];let last;do{last=rd(1);let typ=rd(2);if(typ===0){bit=(bit+7)&~7;let n=rd(16),check=rd(16);if((n^check)!==65535)throw Error("stored");for(let i=0;i<n;i++)out[p++]=rd(8);continue}let lit,dist;if(typ===1){lit=huff(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));dist=huff(Array(32).fill(5))}else if(typ===2){let nl=rd(5)+257,nd=rd(5)+1,nc=rd(4)+4,order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15],cl=Array(19).fill(0);for(let i=0;i<nc;i++)cl[order[i]]=rd(3);let ch=huff(cl),ls=[];while(ls.length<nl+nd){let s=ch();if(s<=15)ls.push(s);else{let k=s===16?rd(2)+3:s===17?rd(3)+3:rd(7)+11;let val=s===16?ls.at(-1):0;while(k--)ls.push(val)}}if(ls.length!==nl+nd)throw Error("length");lit=huff(ls.slice(0,nl));dist=huff(ls.slice(nl))}else throw Error("type");while(true){let s=lit();if(s<256)out[p++]=s;else if(s===256)break;else{let i=s-257,n=lb[i]+rd(le[i]),d=dist(),back=db[d]+rd(de[d]);if(back>p||p+n>size)throw Error("distance");while(n--){out[p]=out[p-back];p++}}}}while(!last);if(p!==size)throw Error("size "+p+" "+size);return out}

function unzip(a){let v=new DataView(a.buffer),i=0,o={};while(i+4<=a.length&&v.getUint32(i,true)===0x04034b50){let method=v.getUint16(i+8,true),crc=v.getUint32(i+14,true),c=v.getUint32(i+18,true),u=v.getUint32(i+22,true),nl=v.getUint16(i+26,true),el=v.getUint16(i+28,true),name=String.fromCharCode(...a.slice(i+30,i+30+nl));if(c===4294967295){u=Number(v.getBigUint64(i+30+nl+4,true));c=Number(v.getBigUint64(i+30+nl+12,true))}let raw=a.slice(i+30+nl+el,i+30+nl+el+c),d=method===8?inflate(raw,u):raw;let z=0xffffffff;for(let b of d){z^=b;for(let j=0;j<8;j++)z=(z>>>1)^((z&1)?0xedb88320:0)}if(((z^0xffffffff)>>>0)!==crc)throw Error("CRC "+name);o[name]=d;i+=30+nl+el+c}return o}

function npy(a){let v=new DataView(a.buffer),n=v.getUint16(8,true),h=String.fromCharCode(...a.slice(10,10+n)),off=10+n;let d=h.match(/'descr':\s*'([^']+)'/)[1],shape=h.match(/'shape':\s*\(([^)]*)\)/)[1].split(",").map(x=>x.trim()).filter(Boolean).map(Number),N=shape.reduce((a,b)=>a*b,1);let get;if(d==="<f4")get=i=>v.getFloat32(off+4*i,true);else if(d==="<f8")get=i=>v.getFloat64(off+8*i,true);else if(d==="|b1"||d==="|u1")get=i=>v.getUint8(off+i);else if(d.startsWith("<U")){let w=+d.slice(2);get=i=>{let s="";for(let j=0;j<w;j++){let c=v.getUint32(off+4*(w*i+j),true);if(c)s+=String.fromCodePoint(c)}return s}}else throw Error("npy dtype "+d);return {d,shape,N,get}}


function analyze(t,prov,b64,unzip,npy){
 const csv=s=>{let l=s.trim().split(/\r?\n/),h=l.shift().split(",");return l.map(x=>{let v=x.split(",");if(v.length!==h.length)throw Error("CSV");return Object.fromEntries(h.map((k,i)=>[k,v[i]]))})};
 const fin=Number.isFinite,num=x=>x!==""&&x!=null&&fin(+x)?+x:null,sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,group=(a,f)=>{let m=new Map();for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},map=(a,k)=>new Map(a.map(x=>[x[k],x])),avg=(a,k)=>mean(a.map(x=>x[k]).filter(fin));
 const [raw,tr,st,con,coords,vegetation]=t.slice(0,6).map(csv),tm=map(tr,"species"),sm=map(st,"species"),cm=map(con,"species"),xy=map(coords,"forest"),vg=map(vegetation,"forest");
 const z=unzip(b64(t[6])),nn=npy(z["names.npy"]),aa=npy(z["ages_ma.npy"]),N=nn.N,names=Array.from({length:N},(_,i)=>nn.get(i)),si=new Map(names.map((s,i)=>[s,i])),ages=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>2*mean(Array.from({length:aa.shape[0]},(_,k)=>aa.get(k*N*N+i*N+j)))));
 const axes={AR:[tm,"AR",1],WL:[tm,"WL_N_m2",1],PF:[tm,"PF",1],duration:[tm,"duration",1],Band:[tm,"Band",1],ARreported:[cm,"aspect.ratio",1],PFreported:[cm,"peak.f",1],plant:[sm,"dphy_plant",0],invert:[sm,"dphy_invertebrate",0],vert:[sm,"dphy_vertebrate",0]};
 const zs={},scales={};for(let [k,[src,col,log]] of Object.entries(axes)){let a=names.map(s=>{let x=num(src.get(s)?.[col]);return [s,x===null?null:log?x>0?Math.log(x):null:x/100]}).filter(x=>fin(x[1]));let mu=mean(a.map(x=>x[1])),sd=Math.sqrt(mean(a.map(x=>(x[1]-mu)**2)));zs[k]=new Map(a.map(([s,x])=>[s,sd>0?(x-mu)/sd:0]));scales[k]={n:a.length,mu,sd}}
 const blocks={all_tree:[],wing_call_common:["AR","WL","PF","duration","Band"],reported_AR_PF:["ARreported","PFreported"],diet:["plant","invert","vert"],reported_diet_common:["ARreported","PFreported","plant","invert","vert"],all_measured_common:["AR","WL","PF","duration","Band","plant","invert","vert"]};
 const rows=raw.filter(x=>!/pedras/i.test(x.forest)&&x.tree_match==="True"&&+x.records>=5&&+x.effort_ratio>0).map(x=>{let n=Math.min(+x.records,30),h=n*+x.high/+x.records+.5,l=n*+x.low/+x.records+.5;return {method:x.method,forest:x.forest,condition:x.condition,species:x.species,q:h/+x.effort_ratio/(h/+x.effort_ratio+l)}});
 const panels=Array.from(group(rows,x=>x.method+"|"+x.forest+"|"+x.condition).values()).filter(g=>g.length>=2),records=[],direction=[],tax=[];
 function calc(g,d){let n=g.length,q=g.map(x=>x.q),m=mean(q),u=q.map(x=>x/(n*m)),l=q.map(x=>(1-x)/(n*(1-m))),dev=q.map(x=>x-m),Q=0,B=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++){let a=d(g[i].species,g[j].species);Q+=a/n**2;B-=a*dev[i]*dev[j]/(n*n*m*(1-m))}return {Q,B,f:Q>1e-12?Math.max(0,B)/Q:null,tv:sum(u.map((x,i)=>Math.abs(x-l[i])))/2}}
 const id=(a,b)=>+(a!==b),phy=(a,b)=>ages[si.get(a)][si.get(b)],fd=keys=>(a,b)=>sum(keys.map(k=>(zs[k].get(a)-zs[k].get(b))**2));
 for(let panel of panels)for(let [block,keys] of Object.entries(blocks)){let g=panel.filter(x=>keys.every(k=>zs[k].has(x.species)));if(g.length<5)continue;let s=calc(g,id),base={method:g[0].method,forest:g[0].forest,condition:g[0].condition,block,n:g.length,species_TV:s.tv,species_f:s.f,canopy:num(xy.get(g[0].forest)?.canopy),profile:num(vg.get(g[0].forest)?.profile)},metrics={phy};if(keys.includes("AR")){metrics.wing=fd(["AR","WL"]);metrics.call=fd(["PF","duration","Band"])}if(keys.includes("ARreported")){metrics.AR=fd(["ARreported"]);metrics.PF=fd(["PFreported"]);metrics.ARPF=fd(["ARreported","PFreported"])}if(keys.includes("plant"))metrics.diet=fd(["plant","invert","vert"]);
 for(let [axis,d] of Object.entries(metrics)){let a=calc(g,d);if(a.f!==null&&s.f>1e-12)records.push({...base,axis,Q:a.Q,B:a.B,f:a.f,excess:a.f-s.f,ratio:a.f/s.f})}
 let m=mean(g.map(x=>x.q)),gen=group(g,x=>x.species.split("_")[0]);for(let k of keys){let centers=new Map([...gen].map(([key,v])=>[key,mean(v.map(x=>zs[k].get(x.species)))]));let d=sum(g.map(x=>zs[k].get(x.species)*(x.q-m)))/(g.length*m*(1-m)),between=sum(g.map(x=>centers.get(x.species.split("_")[0])*(x.q-m)))/(g.length*m*(1-m));direction.push({...base,axis:k,delta_z:d,delta_raw:axes[k][2]?Math.exp(d*scales[k].sd)-1:d*scales[k].sd,between_genus:between,within_genus:d-between})}
 }
 function forestAvg(a,keys,valkeys){return [...group(a,x=>keys.map(k=>x[k]).join("|")).values()].map(g=>({...Object.fromEntries(keys.map(k=>[k,g[0][k]])),conditions:g.length,...Object.fromEntries(valkeys.map(k=>[k,avg(g,k)]))}))}
 const forests=forestAvg(records,["method","forest","block","axis"],["n","species_TV","species_f","canopy","profile","Q","B","f","excess","ratio"]),dirs=forestAvg(direction,["method","forest","block","axis"],["n","canopy","profile","delta_z","delta_raw","between_genus","within_genus"]);
 const rank=a=>{let z=a.map((v,i)=>[v,i]).sort((a,b)=>a[0]-b[0]),r=[];for(let i=0;i<z.length;){let j=i+1;while(j<z.length&&z[j][0]===z[i][0])j++;for(let k=i;k<j;k++)r[z[k][1]]=(i+j-1)/2;i=j}return r},cov=(a,b)=>{let x=mean(a),y=mean(b);return mean(a.map((v,i)=>(v-x)*(b[i]-y)))},cor=(a,b)=>{let v=Math.sqrt(cov(a,a)*cov(b,b));return v>0?cov(a,b)/v:null};
 function rho(g,x,y){let a=g.filter(r=>fin(r[x])&&fin(r[y]));return{n:a.length,rho:a.length>=3?cor(rank(a.map(r=>r[x])),rank(a.map(r=>r[y]))):null}}
 let sorting=[],dirsummary=[];for(let g of group(forests,x=>[x.method,x.block,x.axis].join("|")).values()){let a=g[0];sorting.push({method:a.method,block:a.block,axis:a.axis,forests:g.length,expected:avg(g,"species_f"),observed:avg(g,"f"),excess:avg(g,"excess"),ratio:avg(g,"f")/avg(g,"species_f"),positive:g.filter(x=>x.excess>1e-12).length,canopy_f:rho(g,"canopy","f"),canopy_excess:rho(g,"canopy","excess")})}
 for(let g of group(dirs,x=>[x.method,x.block,x.axis].join("|")).values()){let a=g[0];dirsummary.push({method:a.method,block:a.block,axis:a.axis,forests:g.length,delta_z:avg(g,"delta_z"),geometric_ratio:axes[a.axis][2]?Math.exp(avg(g,"delta_z")*scales[a.axis].sd):null,raw_diff:avg(g,"delta_raw"),positive:g.filter(x=>x.delta_z>1e-12).length,negative:g.filter(x=>x.delta_z< -1e-12).length,between_genus:avg(g,"between_genus"),within_genus:avg(g,"within_genus"),canopy:rho(g,"canopy","delta_z"),canopy_between:rho(g,"canopy","between_genus"),canopy_within:rho(g,"canopy","within_genus"),profile:rho(g,"profile","delta_z")})}
 const sf=forestAvg(rows.filter(x=>x.method==="capture"&&xy.has(x.forest)),["species","forest"],["q"]);
 function fitFE(g,columns){let X=g.map(x=>columns.map(c=>x[c])),y=g.map(x=>Math.log(x.q/(1-x.q))),G=[...group(g.map((x,i)=>({x,i})),a=>a.x.species).values(),...group(g.map((x,i)=>({x,i})),a=>a.x.forest).values()].map(v=>v.map(x=>x.i));let v=[y,...columns.map((c,j)=>X.map(x=>x[j]))],res=v.map(a=>{a=[...a];for(let it=0;it<500;it++){let max=0;for(let ids of G){let m=mean(ids.map(i=>a[i]));max=Math.max(max,Math.abs(m));for(let i of ids)a[i]-=m}if(max<1e-12)break}return a});let [r,...x]=res,p=x.length,A=x.map((a,i)=>[...x.map(b=>sum(a.map((v,j)=>v*b[j]))),sum(a.map((v,j)=>v*r[j]))]);for(let k=0;k<p;k++){let ix=k;for(let i=k+1;i<p;i++)if(Math.abs(A[i][k])>Math.abs(A[ix][k]))ix=i;[A[ix],A[k]]=[A[k],A[ix]];if(Math.abs(A[k][k])<1e-9)return null;let d=A[k][k];for(let j=k;j<=p;j++)A[k][j]/=d;for(let i=0;i<p;i++){if(i===k)continue;let d=A[i][k];for(let j=k;j<=p;j++)A[i][j]-=d*A[k][j]}}
 let beta=A.map(a=>a[p]),residual=r.map((v,i)=>v-sum(beta.map((b,j)=>b*x[j][i])));return{beta:Object.fromEntries(columns.map((c,j)=>[c,beta[j]])),base_SD:Math.sqrt(mean(r.map(x=>x*x))),residual_SD:Math.sqrt(mean(residual.map(x=>x*x))),rows:g.length,species:new Set(g.map(x=>x.species)).size,forests:new Set(g.map(x=>x.forest)).size}}
 const env={};for(let [k,m] of [["canopy",xy],["profile",vg]]){let a=[...m.values()].map(x=>num(x[k])).filter(fin),mu=mean(a);env[k]={mean:mu,sd:Math.sqrt(mean(a.map(x=>(x-mu)**2)))}}
 const traitKeys=["ARreported","PFreported","plant"],fits=[],fitRows=[];
 for(let axes of [["canopy"],["profile"],["canopy","profile"]]){let g=sf.filter(x=>traitKeys.every(k=>zs[k].has(x.species))&&axes.every(k=>num((k==="canopy"?xy:vg).get(x.forest)?.[k])!==null)).map(x=>({...x,...Object.fromEntries(axes.flatMap(k=>traitKeys.map(a=>[a+"_"+k,zs[a].get(x.species)*(num((k==="canopy"?xy:vg).get(x.forest)[k])-env[k].mean)/env[k].sd])))}));let changed=true;while(changed){let sp=group(g,x=>x.species),fo=group(g,x=>x.forest),v=g.filter(x=>sp.get(x.species).length>=2&&fo.get(x.forest).length>=2);changed=v.length!==g.length;g=v}
 for(let keys of [["ARreported"],["PFreported"],["plant"],["ARreported","PFreported"],traitKeys]){let columns=axes.flatMap(k=>keys.map(a=>a+"_"+k)),f=fitFE(g,columns);if(f)fits.push({environment:axes.join("+"),model:keys.join("+"),...f})}fitRows.push(...g.map(x=>({environment:axes.join("+"),...x})))}
 // Same 109 rows: disentangle canopy and profile by fitting each environment alone and both jointly.
 let common=fitRows.filter(x=>x.environment==="canopy+profile");for(let axes of [["canopy"],["profile"]]){let f=fitFE(common,axes.flatMap(k=>traitKeys.map(a=>a+"_"+k)));fits.push({environment:axes.join("+"),model:"ALL_TRAITS_COMMON_BOTH_ENV_ROSTER",...f})}
 return{summary:{sourceCommit:"aa3f56ab45d8323b56c66664899fce14848139f0",provenance:prov,treeDraws:aa.shape[0],scales,env,panels:panels.length,forests:new Set(panels.map(x=>x[0].forest)).size,sorting,dirsummary,fits},forests,dirs,records,fitRows};
}
function csvout(a){let h=[...new Set(a.flatMap(x=>Object.keys(x)))];return h.join(",")+"\n"+a.map(x=>h.map(k=>x[k]===null||x[k]===undefined?"":String(x[k])).join(",")).join("\n")+"\n"}
const prov=[
  {
    "path": "all_pair_layer_transfer/field_inventory.csv",
    "blob": "e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
  },
  {
    "path": "traits.csv",
    "blob": "4918c802c8eced5472e6e6bf791ee597abd6973f"
  },
  {
    "path": "global_strategy_layers/observed_species_strategy.csv",
    "blob": "cd6ff6b0c3bddb43e74635995e8fe47d1da34c0c"
  },
  {
    "path": "all_pair_layer_transfer/pair_rank/vegetation/reported_traits.csv",
    "blob": "8a3a615e08a42f15df6baf319bd5393d13d801fa"
  },
  {
    "path": "all_pair_layer_transfer/sdm_forest_inputs.csv",
    "blob": "b896c98dd12d178db2e20c13fd8c50f629b41c43"
  },
  {
    "path": "all_pair_layer_transfer/pair_rank/vegetation/sites.csv",
    "blob": "d902450a2400135b86a0cfcc205a988a2d09b7b5"
  },
  {
    "path": "all_pair_layer_transfer/node_ages.npz",
    "blob": "f94a6f2547711512d8191e69861d331936bfc12a"
  },
  {
    "path": "height_sdm/v2_pr104_potential_replay.cjs",
    "blob": "923902c008e635c124182ab2edfc986dc75db0c5"
  }
];const root=path.resolve(__dirname,'../..');const t=prov.map((p,i)=>i===6?fs.readFileSync(path.join(root,p.path)).toString('base64'):fs.readFileSync(path.join(root,p.path),'utf8'));
const r=analyze(t,prov,b64,unzip,npy);fs.writeFileSync(path.join(__dirname,'summary.json'),JSON.stringify(r.summary,null,2)+'\n');for(let [k,n] of Object.entries({forests:'forest_sorting.csv',dirs:'forest_trait_directions.csv',records:'panel_sorting.csv',fitRows:'matched_interaction_rows.csv'}))fs.writeFileSync(path.join(__dirname,n),csvout(r[k]));
