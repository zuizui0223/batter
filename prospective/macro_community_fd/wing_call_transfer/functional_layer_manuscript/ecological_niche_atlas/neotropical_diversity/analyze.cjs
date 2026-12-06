// Rebuild with Node.js from the pinned source files.
const fs=require('node:fs'),path=require('node:path');
function b64(s){let acc=0,n=0,b=[];const a="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";for(const c of s){const v=a.indexOf(c);if(v<0)continue;acc=(acc<<6)|v;n+=6;if(n>=8){n-=8;b.push((acc>>n)&255)}}return Uint8Array.from(b)}

function inflate(src,size){let bit=0,out=new Uint8Array(size),p=0;const rd=n=>{let v=0;for(let i=0;i<n;i++,bit++){if(bit>=src.length*8)throw Error("end");v|=((src[bit>>3]>>(bit&7))&1)<<i}return v};function huff(ls){let count=Array(16).fill(0),next=Array(16).fill(0),m=new Map;for(let l of ls)if(l)count[l]++;let code=0;for(let l=1;l<=15;l++){code=(code+count[l-1])<<1;next[l]=code}ls.forEach((l,s)=>{if(!l)return;let c=next[l]++,r=0;for(let i=0;i<l;i++)r=(r<<1)|((c>>i)&1);m.set((1<<l)|r,s)});return ()=>{let c=0;for(let l=1;l<=15;l++){c|=rd(1)<<(l-1);let s=m.get((1<<l)|c);if(s!==undefined)return s}throw Error("huff")}}const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];let last;do{last=rd(1);let typ=rd(2);if(typ===0){bit=(bit+7)&~7;let n=rd(16),check=rd(16);if((n^check)!==65535)throw Error("stored");for(let i=0;i<n;i++)out[p++]=rd(8);continue}let lit,dist;if(typ===1){lit=huff(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));dist=huff(Array(32).fill(5))}else if(typ===2){let nl=rd(5)+257,nd=rd(5)+1,nc=rd(4)+4,order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15],cl=Array(19).fill(0);for(let i=0;i<nc;i++)cl[order[i]]=rd(3);let ch=huff(cl),ls=[];while(ls.length<nl+nd){let s=ch();if(s<=15)ls.push(s);else{let k=s===16?rd(2)+3:s===17?rd(3)+3:rd(7)+11;let val=s===16?ls.at(-1):0;while(k--)ls.push(val)}}if(ls.length!==nl+nd)throw Error("length");lit=huff(ls.slice(0,nl));dist=huff(ls.slice(nl))}else throw Error("type");while(true){let s=lit();if(s<256)out[p++]=s;else if(s===256)break;else{let i=s-257,n=lb[i]+rd(le[i]),d=dist(),back=db[d]+rd(de[d]);if(back>p||p+n>size)throw Error("distance");while(n--){out[p]=out[p-back];p++}}}}while(!last);if(p!==size)throw Error("size "+p+" "+size);return out}

function unzip(a){let v=new DataView(a.buffer),i=0,o={};while(i+4<=a.length&&v.getUint32(i,true)===0x04034b50){let method=v.getUint16(i+8,true),crc=v.getUint32(i+14,true),c=v.getUint32(i+18,true),u=v.getUint32(i+22,true),nl=v.getUint16(i+26,true),el=v.getUint16(i+28,true),name=String.fromCharCode(...a.slice(i+30,i+30+nl));if(c===4294967295){u=Number(v.getBigUint64(i+30+nl+4,true));c=Number(v.getBigUint64(i+30+nl+12,true))}let raw=a.slice(i+30+nl+el,i+30+nl+el+c),d=method===8?inflate(raw,u):raw;let z=0xffffffff;for(let b of d){z^=b;for(let j=0;j<8;j++)z=(z>>>1)^((z&1)?0xedb88320:0)}if(((z^0xffffffff)>>>0)!==crc)throw Error("CRC "+name);o[name]=d;i+=30+nl+el+c}return o}

function npy(a){let v=new DataView(a.buffer),n=v.getUint16(8,true),h=String.fromCharCode(...a.slice(10,10+n)),off=10+n;let d=h.match(/'descr':\s*'([^']+)'/)[1],shape=h.match(/'shape':\s*\(([^)]*)\)/)[1].split(",").map(x=>x.trim()).filter(Boolean).map(Number),N=shape.reduce((a,b)=>a*b,1);let get;if(d==="<f4")get=i=>v.getFloat32(off+4*i,true);else if(d==="<f8")get=i=>v.getFloat64(off+8*i,true);else if(d==="|b1"||d==="|u1")get=i=>v.getUint8(off+i);else if(d.startsWith("<U")){let w=+d.slice(2);get=i=>{let s="";for(let j=0;j<w;j++){let c=v.getUint32(off+4*(w*i+j),true);if(c)s+=String.fromCodePoint(c)}return s}}else throw Error("npy dtype "+d);return {d,shape,N,get}}


function decodeNC(bytes,inflate){
 const v=new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength),u64=o=>Number(v.getBigUint64(o,true)),asc=(o,n)=>String.fromCharCode(...bytes.slice(o,o+n)),check=(x,m)=>{if(!x)throw Error(m)};
 function hdr(o){check(asc(o,4)==="OHDR","object header");let flag=bytes[o+5],a=o+6+(flag&32?16:0)+(flag&16?4:0),sz=1<<(flag&3),len=sz===1?bytes[a]:sz===2?v.getUint16(a,true):sz===4?v.getUint32(a,true):u64(a),m=[];function chunk(a,e){while(a+4<=e){let t=bytes[a],n=v.getUint16(a+1,true),d=a+4+(flag&4?2:0);if(d+n>e)break;if(t===16){let off=u64(d),nn=u64(d+8);check(asc(off,4)==="OCHK","continuation");chunk(off+4,off+nn-4)}else if(t!==0)m.push({t,d,n});a=d+n}}chunk(a+sz,a+sz+len);return m}
 function strings(addr,n){const m=hdr(addr).find(x=>x.t===8),a=u64(m.d+2),heaps=new Map();return Array.from({length:n},(_,i)=>{let o=a+i*16,len=v.getUint32(o,true),heap=u64(o+4),idx=v.getUint32(o+12,true);if(!heaps.has(heap)){check(asc(heap,4)==="GCOL","heap");let end=heap+u64(heap+8),p=heap+16,entries=new Map();while(p+16<=end){let id=v.getUint16(p,true),size=u64(p+8);if(id===0)break;entries.set(id,asc(p+16,size));p+=16+Math.ceil(size/8)*8}heaps.set(heap,entries)}let s=heaps.get(heap).get(idx);check(s&&s.length===len,"heap string");return s})}
 function chunks(addr,callback){let m=hdr(addr),space=m.find(x=>x.t===1),layout=m.find(x=>x.t===8),rank=bytes[space.d+1],dims=Array.from({length:rank},(_,i)=>u64(space.d+4+i*8)),d=layout.d;check(bytes[d]===3&&bytes[d+1]===2&&bytes[d+2]===rank+1,"chunked layout");let cs=Array.from({length:rank},(_,i)=>v.getUint32(d+11+i*4,true)),elem=v.getUint32(d+11+rank*4,true);check(elem===4,"float32");let total=cs.reduce((a,b)=>a*b,1);let count=0;
 function visit(o){check(asc(o,4)==="TREE"&&bytes[o+4]===1,"tree");let level=bytes[o+5],n=v.getUint16(o+6,true),keysize=8+8*(rank+1),p=o+24;for(let i=0;i<n;i++,p+=keysize+8){let size=v.getUint32(p,true),mask=v.getUint32(p+4,true),off=Array.from({length:rank},(_,j)=>u64(p+8+8*j)),ptr=u64(p+keysize);if(level>0){visit(ptr);continue}let raw=bytes.slice(ptr,ptr+size);if(!(mask&2)){check((raw[0]&15)===8,"zlib");raw=inflate(raw.slice(2,-4),total*4)}check(raw.length===total*4,"chunk size");let a;if(mask&1){a=new Float32Array(raw.buffer,raw.byteOffset,total)}else{let data=new Uint8Array(total*4);for(let k=0;k<4;k++)for(let j=0;j<total;j++)data[4*j+k]=raw[k*total+j];a=new Float32Array(data.buffer)}callback(a,off,cs,dims);count++}}
 visit(u64(d+3));return {dims,cs,count}}
 const models=strings(581,4),species=strings(1065,73),layers=strings(1482,2);check(models.join(",")==="BM,canopy_BM,canopy_BM_trait_roster,canopy_traits"&&layers.join(",")==="lower,upper","model labels");
 const one=addr=>{let a;chunks(addr,(z,off,cs,dims)=>{check(!a&&off.every(x=>x===0),"single chunk");a=z});return a};
 const lat=one(20994),lon=one(26702),canopy=one(33098),wood=one(38796),H=one(39420),N=lat.length;
 let rows=[],by=new Map();for(let s=0;s<species.length;s++)for(let j=0;j<N;j++){let h=H[s*N+j];if(h>0&&h<=1){let row={species:species[s],si:s,cell:j,lat:lat[j],lon:lon[j],canopy:canopy[j],wood:wood[j],H:h,L:Array(4).fill(null),U:Array(4).fill(null)};rows.push(row);by.set(s*N+j,row)}}check(N===51120,"grid");
 let layout=chunks(39899,(a,off,cs)=>{let [m0,s0,l0,y0,x0]=off,[nm,ns,nl,ny,nx]=cs;for(let m=0;m<nm;m++)for(let s=0;s<ns;s++){if(s+s0>=species.length)continue;for(let y=0;y<ny;y++)for(let x=0;x<nx;x++){let r=by.get((s+s0)*N+(y+y0)*360+x+x0);if(!r)continue;let val=a[(((m*ns+s)*nl)*ny+y)*nx+x];if(val>=0&&val<=1)r[l0===0?"L":"U"][m+m0]=val}}});
 let counts=[0,0,0,0],maxError=0;for(let r of rows){for(let m=0;m<4;m++){if(r.L[m]!==null&&r.U[m]!==null){counts[m]++;maxError=Math.max(maxError,Math.abs(r.L[m]+r.U[m]-r.H))}else check(r.L[m]===null&&r.U[m]===null,"missing layer mismatch")}}
 check(maxError<1e-6&&rows.length===28810&&counts[0]===28810&&counts[1]===28810&&counts[2]===5473&&counts[3]===5473,"source counts and mass");return {models,species,rows,counts,maxError,layout};
}
function analyze(t,prov,b64,inflate,unzip,npy,decodeNC){
 const csv=s=>{let l=s.trim().split(/\r?\n/),h=l.shift().split(",");return l.map(x=>{let v=x.split(",");if(v.length!==h.length)throw Error("csv");return Object.fromEntries(h.map((k,i)=>[k,v[i]]))})};
 const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,fin=Number.isFinite,num=x=>x!==""&&x!=null&&fin(+x)?+x:null;
 const group=(a,f)=>{let m=new Map();for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},map=(a,k)=>new Map(a.map(x=>[x[k],x]));
 const cov=(a,b)=>{let x=mean(a),y=mean(b);return mean(a.map((v,i)=>(v-x)*(b[i]-y)))};
 const rank=a=>{let z=a.map((v,i)=>[v,i]).sort((a,b)=>a[0]-b[0]),r=[];for(let i=0;i<z.length;){let j=i+1;while(j<z.length&&z[j][0]===z[i][0])j++;for(let k=i;k<j;k++)r[z[k][1]]=(i+j-1)/2;i=j}return r};
 const rho=(a,b)=>{a=rank(a);b=rank(b);let v=Math.sqrt(cov(a,a)*cov(b,b));return v>0?cov(a,b)/v:null};
 const avg=(g,k)=>mean(g.map(x=>x[k]).filter(fin));
 const data=decodeNC(b64(t[0]),inflate),z=unzip(b64(t[2])),nn=npy(z["names.npy"]),aa=npy(z["ages_ma.npy"]),N=nn.N;
 const names=Array.from({length:N},(_,i)=>nn.get(i)),si=new Map(names.map((x,i)=>[x,i])),ages=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>2*mean(Array.from({length:aa.shape[0]},(_,k)=>aa.get(k*N*N+i*N+j)))));
 const [tr,st,con,raw,coords,vegetation]=[3,4,5,7,8,9].map(i=>csv(t[i]));
 const tm=map(tr,"species"),sm=map(st,"species"),cm=map(con,"species"),xy=map(coords,"forest"),vg=map(vegetation,"forest");
 const specs={wing:["AR","WL_N_m2"],call:["PF","duration","Band"],diet:["dphy_plant","dphy_vertebrate","dphy_invertebrate"],fineARPF:["aspect.ratio","peak.f"]},zt={},scales={};
 for(let [b,keys] of Object.entries(specs)){let src=b==="diet"?sm:b==="fineARPF"?cm:tm;let v=names.map(s=>({s,v:keys.map(k=>{let x=num(src.get(s)?.[k]);return b==="diet"?x===null?null:x/100:x>0?Math.log(x):null})})).filter(x=>x.v.every(fin));let mu=keys.map((_,j)=>mean(v.map(x=>x.v[j]))),sd=mu.map((m,j)=>Math.sqrt(mean(v.map(x=>(x.v[j]-m)**2))));zt[b]=new Map(v.map(x=>[x.s,x.v.map((v,j)=>sd[j]>1e-12?(v-mu[j])/sd[j]:0)]));scales[b]={n:v.length,mu,sd}}
 const phy=(a,b)=>ages[si.get(a)][si.get(b)],id=(a,b)=>+(a!==b),fd=b=>(a,c)=>sum(zt[b].get(a).map((v,i)=>(v-zt[b].get(c)[i])**2));
 let closure=0;
 function part(g,d){if(g.length<2)return null;let W=sum(g.map(x=>x.H)),w=g.map(x=>x.H/W),m=sum(w.map((x,i)=>x*g[i].q));if(!(m>1e-12&&m<1-1e-12))return null;let u=g.map((x,i)=>w[i]*x.q/m),l=g.map((x,i)=>w[i]*(1-x.q)/(1-m)),Q=0,U=0,L=0,C=0;for(let i=0;i<g.length;i++)for(let j=0;j<g.length;j++){let z=d(g[i].species,g[j].species);if(!fin(z))throw Error("distance");Q+=w[i]*w[j]*z;U+=u[i]*u[j]*z;L+=l[i]*l[j]*z;C+=u[i]*l[j]*z}let B=m*(1-m)*(2*C-U-L),e=Math.abs(Q-((1-m)*L+m*U+B));closure=Math.max(e,closure);if(e>1e-7||B<-1e-7)throw Error("Rao");return{Q,B:Math.max(0,B),f:Q>1e-12?Math.max(0,B)/Q:null,m,tv:.5*sum(u.map((x,i)=>Math.abs(x-l[i])))}}
 function read(g){let i=part(g,id),p=part(g,phy),o={n:g.length,species_TV:i?.tv??null,species_f:i?.f??null,phy_Q:p?.Q??null,phy_B:p?.B??null,phy_f:p?.f??null,upper_mass:i?.m??null};for(let b of Object.keys(specs)){let k=g.filter(x=>zt[b].has(x.species)),v=part(k,fd(b));Object.assign(o,{[b+"_n"]:k.length,[b+"_Q"]:v?.Q??null,[b+"_B"]:v?.B??null,[b+"_f"]:v?.f??null})}let k=g.filter(x=>num(sm.get(x.species)?.dphy_plant)!==null),u=sum(k.map(x=>x.H*x.q)),l=sum(k.map(x=>x.H*(1-x.q)));o.plant_n=k.length;o.plant_diff=u>0&&l>0?sum(k.map(x=>x.H*x.q*num(sm.get(x.species).dphy_plant)/100))/u-sum(k.map(x=>x.H*(1-x.q)*num(sm.get(x.species).dphy_plant)/100))/l:null;return o}
 const rows=data.rows.map(r=>({...r,q:r.U.map((v,i)=>v===null?null:v/(v+r.L[i]))}));if(rows.some(r=>!si.has(r.species)))throw Error("tree names");
 const refQ=new Map(),species=[];
 for(const [s,g] of group(rows,x=>x.species)){let q=g.map(x=>x.q[1]),weighted=sum(g.map(x=>x.H*x.q[1]))/sum(g.map(x=>x.H));refQ.set(s,weighted);species.push({species:s,cells:g.length,q_reference:weighted,q_min:Math.min(...q),q_max:Math.max(...q),q_range:Math.max(...q)-Math.min(...q),q_BM:g[0].q[0],plant_fraction:num(sm.get(s)?.dphy_plant),canopy_min:Math.min(...g.map(x=>x.canopy)),canopy_max:Math.max(...g.map(x=>x.canopy))})}
 const metrics=["species_TV","species_f","phy_Q","phy_B","phy_f","wing_Q","wing_B","wing_f","call_Q","call_B","call_f","diet_f","fineARPF_f","plant_diff","upper_mass"];
 const support=k=>k.startsWith("wing_")?"wing_n":k.startsWith("call_")?"call_n":k.startsWith("diet_")?"diet_n":k.startsWith("fineARPF_")?"fineARPF_n":k==="plant_diff"?"plant_n":"n";
 let cells=[],traits=[];
 for(const [cell,g] of group(rows,x=>x.cell)){let z=g[0],x={cell,lat:z.lat,lon:z.lon,canopy:z.canopy,wood:z.wood,roster:g.map(x=>x.species).sort().join(";")};let full=read(g.map(r=>({...r,q:r.q[1]}))),fixed=read(g.map(r=>({...r,q:refQ.get(r.species)}))),bm=read(g.map(r=>({...r,q:r.q[0]}))),equal=read(g.map(r=>({...r,H:1,q:refQ.get(r.species)})));let o={...x,...full};for(let k of metrics){o["fixed_"+k]=fixed[k];o["BM_"+k]=bm[k];o["equal_"+k]=equal[k];o["delta_"+k]=fin(full[k])&&fin(fixed[k])?full[k]-fixed[k]:null}cells.push(o);
 let a=g.filter(r=>r.q[2]!==null&&r.q[3]!==null);if(a.length){let base=read(a.map(r=>({...r,q:r.q[2]}))),add=read(a.map(r=>({...r,q:r.q[3]})));let o={...x,...add};o.roster=a.map(r=>r.species).sort().join(";");for(let k of metrics){o["base_"+k]=base[k];o["delta_"+k]=fin(base[k])&&fin(add[k])?add[k]-base[k]:null}traits.push(o)}}
 const main=cells.filter(x=>x.n>=5),traitMain=traits.filter(x=>x.n>=5),decomp={};
 for(let k of metrics){let g=main.filter(x=>x[support(k)]>=5&&fin(x[k])&&fin(x["fixed_"+k]));if(g.length<3)continue;let y=g.map(x=>x[k]),f=g.map(x=>x["fixed_"+k]),d=g.map(x=>x["delta_"+k]),v=cov(y,y);decomp[k]={n:g.length,full_mean:mean(y),fixed_mean:mean(f),mean_delta:mean(d),mean_abs_delta:mean(d.map(Math.abs)),fixed_share:v>0?cov(f,y)/v:null,context_share:v>0?cov(d,y)/v:null,sd_full:Math.sqrt(v),rho_full_fixed:rho(y,f),rho_canopy_full:rho(g.map(x=>x.canopy),y),rho_canopy_fixed:rho(g.map(x=>x.canopy),f),rho_canopy_delta:rho(g.map(x=>x.canopy),d),rho_lat_full:rho(g.map(x=>x.lat),y)}}
 let tSummary={};for(let k of metrics){let g=traitMain.filter(x=>x[support(k)]>=5&&fin(x[k])&&fin(x["base_"+k]));if(g.length)tSummary[k]={n:g.length,base:avg(g,"base_"+k),traits:avg(g,k),delta:avg(g,"delta_"+k),positive:g.filter(x=>x["delta_"+k]>0).length}}
 let bands=[];for(let [band,g] of group(main,x=>x.lat< -15?"15–26S":x.lat< -5?"5–15S":x.lat<5?"5S–5N":"5–9N")){let o={band,cells:g.length,n:avg(g,"n"),canopy:avg(g,"canopy")};for(let k of ["species_TV","phy_f","phy_B","wing_f","wing_B","call_f","call_B","diet_f","plant_diff"]){let f=g.filter(x=>x[support(k)]>=5);for(let pre of ["","fixed_","delta_"])o[pre+k]=avg(f,pre+k)}bands.push(o)}
 const obs=raw.filter(x=>x.method==="capture"&&!/pedras/i.test(x.forest)&&x.tree_match==="True"&&+x.records>=5&&+x.effort_ratio>0&&xy.has(x.forest)).map(x=>{let n=Math.min(+x.records,30),h=n*+x.high/+x.records+.5,l=n*+x.low/+x.records+.5;return{species:x.species,forest:x.forest,q:h/+x.effort_ratio/(h/+x.effort_ratio+l),canopy:num(xy.get(x.forest)?.canopy),profile:num(vg.get(x.forest)?.profile)}});
 const obsSF=Array.from(group(obs,x=>x.species+"|"+x.forest).values()).map(g=>({...g[0],q:avg(g,"q")})),within=[];
 for(let [s,g] of group(obsSF,x=>x.species)){for(let axis of ["canopy","profile"]){let v=g.filter(x=>fin(x[axis]));if(v.length<3||new Set(v.map(x=>x[axis])).size<3)continue;let a=v.map(x=>x[axis]),b=v.map(x=>x.q),slope=cov(a,b)/cov(a,a);within.push({species:s,axis,forests:v.length,slope,q_range:Math.max(...b)-Math.min(...b),plant_fraction:num(sm.get(s)?.dphy_plant),PF:num(tm.get(s)?.PF)??num(cm.get(s)?.["peak.f"])})}}
 let wSummary={};for(let a of ["canopy","profile"]){let g=within.filter(x=>x.axis===a),plant=g.filter(x=>x.plant_fraction!==null&&x.plant_fraction>=50),inv=g.filter(x=>x.plant_fraction!==null&&x.plant_fraction===0);wSummary[a]={species:g.length,mean_slope:avg(g,"slope"),positive:g.filter(x=>x.slope>0).length,plant_species:plant.length,plant_mean:avg(plant,"slope"),nonplant_species:inv.length,nonplant_mean:avg(inv,"slope")}}
 return {summary:{provenance:prov,sourceCounts:data.counts,sourceMassError:data.maxError,treeDraws:aa.shape[0],scales,map:{species:species.length,cells:cells.length,primary:main.length,traitCells:traits.length,traitPrimary:traitMain.length,traitSpecies:new Set(rows.filter(x=>x.q[3]!==null).map(x=>x.species)).size,decomposition:decomp,traitAddition:tSummary,bands,mean_q_range:avg(species,"q_range"),top_q_range:[...species].sort((a,b)=>b.q_range-a.q_range).slice(0,5)},observed:{forests:new Set(obsSF.map(x=>x.forest)).size,species:new Set(obsSF.map(x=>x.species)).size,speciesForest:obsSF.length,within:wSummary},maxRaoClosure:closure},cells,traits,species,bands,within,obsSF};
}
function csvout(rows){let keys=Object.keys(rows[0]);return keys.join(",")+"\n"+rows.map(x=>keys.map(k=>x[k]==null?"":String(x[k])).join(",")).join("\n")+"\n"}
const prov=[
  {
    "path": "all_pair_layer_transfer/bat_layer_sdm.nc",
    "blob": "c12bda019154a175907be581927563987136111b"
  },
  {
    "path": "height_sdm/v2_pr104_potential_replay.cjs",
    "blob": "923902c008e635c124182ab2edfc986dc75db0c5"
  },
  {
    "path": "all_pair_layer_transfer/node_ages.npz",
    "blob": "f94a6f2547711512d8191e69861d331936bfc12a"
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
    "path": "height_sdm/coastline.json",
    "blob": "29ae5aa18c85cc827e28b72418ce0c1459bb8c37"
  },
  {
    "path": "all_pair_layer_transfer/field_inventory.csv",
    "blob": "e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
  },
  {
    "path": "all_pair_layer_transfer/sdm_forest_inputs.csv",
    "blob": "b896c98dd12d178db2e20c13fd8c50f629b41c43"
  },
  {
    "path": "all_pair_layer_transfer/pair_rank/vegetation/sites.csv",
    "blob": "d902450a2400135b86a0cfcc205a988a2d09b7b5"
  }
];
const root=path.resolve(__dirname,'../..');const t=prov.map((x,i)=>[0,2].includes(i)?fs.readFileSync(path.join(root,x.path)).toString('base64'):fs.readFileSync(path.join(root,x.path),'utf8'));
const res=analyze(t,prov,b64,inflate,unzip,npy,decodeNC);
fs.writeFileSync(path.join(__dirname,'summary.json'),JSON.stringify(res.summary,null,2)+'\n');
for(let [k,n] of Object.entries({cells:'neotropical_cells.csv',traits:'matched_trait_cells.csv',species:'species_canopy_responses.csv',bands:'latitude_bands.csv',within:'observed_within_species.csv',obsSF:'observed_species_forest.csv'}))fs.writeFileSync(path.join(__dirname,n),csvout(res[k]));
