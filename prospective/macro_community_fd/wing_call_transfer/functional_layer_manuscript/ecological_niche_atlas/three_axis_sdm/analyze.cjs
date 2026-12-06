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

function analyze(t,prov,b64,inflate,decodeNC){
 const fin=Number.isFinite,num=x=>x!==""&&x!=null&&fin(+x)?+x:null,sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,group=(a,f)=>{let m=new Map();for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},map=(a,k)=>new Map(a.map(x=>[x[k],x])),avg=(a,k)=>mean(a.map(x=>x[k]).filter(fin)),logit=q=>Math.log(q/(1-q)),sig=x=>1/(1+Math.exp(-x));
 const csv=s=>{let l=s.trim().split(/\r?\n/),h=l.shift().split(",");return l.map(x=>{let v=x.split(",");if(v.length!==h.length)throw Error("CSV");return Object.fromEntries(h.map((k,i)=>[k,v[i]]))})};
 function gunzip(x){let g=b64(x),v=new DataView(g.buffer),len=v.getUint32(g.length-4,true),p=10;if(g[3]&4)p+=2+v.getUint16(p,true);for(let flag of [8,16])if(g[3]&flag){while(g[p++]);}if(g[3]&2)p+=2;let a=inflate(g.slice(p,-8),len),crc=0xffffffff;for(let b of a){crc^=b;for(let i=0;i<8;i++)crc=(crc>>>1)^((crc&1)?0xedb88320:0)}if((~crc>>>0)!==v.getUint32(g.length-8,true))throw Error("gzip CRC");let s="";for(let i=0;i<a.length;i+=32000)s+=String.fromCharCode(...a.slice(i,i+32000));return s}
 const source=JSON.parse(t[3]),fit=source.fits.find(x=>x.environment==="canopy+profile"&&x.model==="ARreported+PFreported+plant"),b=fit.beta,keys=["ARreported","PFreported","plant"],env=source.env,scales=source.scales;
 const obs=csv(t[4]).filter(x=>x.environment==="canopy+profile"),traits=map(csv(t[5]),"species"),diet=map(csv(t[6]),"species"),sites=map(csv(t[7]),"forest"),coord=map(csv(t[8]),"forest"),fs=[...new Set(obs.map(x=>x.forest))].sort(),ss=[...new Set(obs.map(x=>x.species))].sort();
 if(obs.length!==109||ss.length!==25||fs.length!==11)throw Error("fit support");
 const zp=(v,k)=>(v-scales[k].mu)/scales[k].sd,ze=(x,k)=>(x-env[k].mean)/env[k].sd;
 const ztraits=new Map(ss.map(s=>[s,{ARreported:zp(Math.log(+traits.get(s)["aspect.ratio"]),"ARreported"),PFreported:zp(Math.log(+traits.get(s)["peak.f"]),"PFreported"),plant:zp(+diet.get(s).dphy_plant/100,"plant")}]));
 const forestEnv=new Map(fs.map(f=>[f,{canopy:+coord.get(f).canopy,profile:+sites.get(f).profile}]));
 const effect=(s,e)=>keys.map(k=>ztraits.get(s)[k]*(b[k+"_canopy"]*ze(e.canopy,"canopy")+b[k+"_profile"]*ze(e.profile,"profile")));
 let inputError=0;for(let x of obs){for(let k of keys)for(let a of ["canopy","profile"])inputError=Math.max(inputError,Math.abs(+x[k+"_"+a]-ztraits.get(x.species)[k]*ze(forestEnv.get(x.forest)[a],a)))}if(inputError>1e-10)throw Error("design mismatch "+inputError);
 let os=obs.map(x=>({...x,y:logit(+x.q),r:logit(+x.q)-sum(effect(x.species,forestEnv.get(x.forest)))})),gS=group(os,x=>x.species),gF=group(os,x=>x.forest),alpha=new Map(ss.map(s=>[s,0])),gamma=new Map(fs.map(f=>[f,0]));let it=0,convergence=Infinity;
 for(;it<2000;it++){let delta=0;for(let s of ss){let v=mean(gS.get(s).map(x=>x.r-gamma.get(x.forest)));delta=Math.max(delta,Math.abs(v-alpha.get(s)));alpha.set(s,v)}for(let f of fs){let v=mean(gF.get(f).map(x=>x.r-alpha.get(x.species)));delta=Math.max(delta,Math.abs(v-gamma.get(f)));gamma.set(f,v)}let offset=mean([...gamma.values()]);for(let f of fs)gamma.set(f,gamma.get(f)-offset);for(let s of ss)alpha.set(s,alpha.get(s)+offset);convergence=delta;if(delta<1e-12)break}
 const residualSD=Math.sqrt(mean(os.map(x=>(x.r-alpha.get(x.species)-gamma.get(x.forest))**2)));if(Math.abs(residualSD-fit.residual_SD)>1e-9||convergence>1e-9)throw Error("FE intercept replay");
 const data=decodeNC(b64(t[1]),inflate),parents=group(data.rows.filter(x=>alpha.has(x.species)),x=>x.cell),allenv=csv(gunzip(t[2])).map(x=>Object.fromEntries(Object.entries(x).map(([k,v])=>[k,+v])));
 // No extrapolation beyond convex hull of actual 11 sites.
 const pts=[...forestEnv.values()].map(x=>[x.canopy,x.profile]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]),cross=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);let lo=[],hi=[];for(let p of pts){while(lo.length>=2&&cross(lo.at(-2),lo.at(-1),p)<=0)lo.pop();lo.push(p)}for(let p of [...pts].reverse()){while(hi.length>=2&&cross(hi.at(-2),hi.at(-1),p)<=0)hi.pop();hi.push(p)}let hull=lo.slice(0,-1).concat(hi.slice(0,-1)),inside=e=>hull.every((p,i)=>cross(p,hull[(i+1)%hull.length],[e.canopy,e.profile])>=-1e-9);
 const pairStore=new Map(),cells=[],parentRows=[],speciesRows=[],observedPairs=[],pairKey=(a,b)=>[a,b].sort().join("|"),grp=s=>+diet.get(s).dphy_plant>=50?"plant":"low_plant";
 const getpair=(a,b)=>{let key=pairKey(a,b);if(!pairStore.has(key))pairStore.set(key,{a,b,group:grp(a)===grp(b)?grp(a)+"_within":"between_diet",n:0,min:Infinity,max:-Infinity,base:alpha.get(a)-alpha.get(b),sumAbs:[0,0,0],sumNet:0,sumCancel:0,reverse:0,opposed:0,sumAbsGapChange:0});return pairStore.get(key)};
 let insideCount=0,inc=0,massErr=0;
 for(let e of allenv){if(!inside(e))continue;insideCount++;let parent=e.parent_row*360+e.parent_col,g=parents.get(parent);if(!g||g.length<2)continue;let a=g.map(x=>{let eff=effect(x.species,e),eta=alpha.get(x.species)+sum(eff),q=sig(eta),q0=sig(alpha.get(x.species));massErr=Math.max(massErr,Math.abs(x.H*q+x.H*(1-q)-x.H));return{s:x.species,H:x.H,e:eff,eta,q,q0}}).sort((x,y)=>x.s.localeCompare(y.s));inc+=a.length;let S=sum(a.map(x=>x.H)),m=sum(a.map(x=>x.H*x.q))/S,m0=sum(a.map(x=>x.H*x.q0))/S,up=a.map(x=>x.H*x.q/(S*m)),down=a.map(x=>x.H*(1-x.q)/(S*(1-m))),tv=sum(up.map((x,i)=>Math.abs(x-down[i])))/2,up0=a.map(x=>x.H*x.q0/(S*m0)),down0=a.map(x=>x.H*(1-x.q0)/(S*(1-m0))),tv0=sum(up0.map((x,i)=>Math.abs(x-down0[i])))/2;
 let abs=[0,0,0],net=0,W=0,rev=0,opp=0,deltaGap=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){let x=a[i],y=a[j],w=x.H*y.H,es=x.e.map((v,k)=>v-y.e[k]),d=x.eta-y.eta,base=alpha.get(x.s)-alpha.get(y.s),pa=getpair(x.s,y.s);let cancel=sum(es.map(Math.abs))-Math.abs(sum(es));let reverse=+(d*base<0),opposed=+(es[1]*es[2]<0);W+=w;for(let k=0;k<3;k++){abs[k]+=w*Math.abs(es[k]);pa.sumAbs[k]+=Math.abs(es[k])}net+=w*Math.abs(sum(es));rev+=w*reverse;opp+=w*opposed;deltaGap+=w*(Math.abs(x.q-y.q)-Math.abs(x.q0-y.q0));pa.n++;pa.min=Math.min(pa.min,d);pa.max=Math.max(pa.max,d);pa.sumNet+=Math.abs(sum(es));pa.sumCancel+=cancel;pa.reverse+=reverse;pa.opposed+=opposed;pa.sumAbsGapChange+=Math.abs(x.q-y.q)-Math.abs(x.q0-y.q0)}
 let total=sum(abs),plantUp=sum(a.map((x,i)=>up[i]*+diet.get(x.s).dphy_plant/100)),plantDown=sum(a.map((x,i)=>down[i]*+diet.get(x.s).dphy_plant/100));
 cells.push({row:e.row,col:e.col,parent,lat:e.lat,lon:e.lon,canopy:e.canopy,profile:e.profile,n:a.length,TV:tv,TVref:tv0,deltaTV:tv-tv0,plant_diff:plantUp-plantDown,upper_mass:m,wing:abs[0]/W,sensory:abs[1]/W,resource:abs[2]/W,net:net/W,cancellation:total>0?1-net/total:0,reverse:rev/W,resource_sensory_opposition:opp/W,mean_gap_delta:deltaGap/W});
 }
 const pairs=[...pairStore.values()].map(p=>({...p,wing:p.sumAbs[0]/p.n,sensory:p.sumAbs[1]/p.n,resource:p.sumAbs[2]/p.n,net:p.sumNet/p.n,cancellation:sum(p.sumAbs)>0?1-p.sumNet/sum(p.sumAbs):0,reverse_frac:p.reverse/p.n,opposition_frac:p.opposed/p.n,mean_gap_delta:p.sumAbsGapChange/p.n,reverses_geographically:p.min<0&&p.max>0}));
 // Exact observed pair contrasts on the fitted field roster. Not independent validation.
 const of=group(os,x=>x.forest),po=new Map();for(let [f,g] of of){g=[...g].sort((a,b)=>a.species.localeCompare(b.species));for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){let x=g[i],y=g[j],k=pairKey(x.species,y.species),a=effect(x.species,forestEnv.get(f)),b=effect(y.species,forestEnv.get(f)),pred=alpha.get(x.species)-alpha.get(y.species)+sum(a.map((v,i)=>v-b[i]));if(!po.has(k))po.set(k,[]);po.get(k).push({forest:f,obs:x.y-y.y,pred})}}
 for(let p of pairs){let g=po.get(pairKey(p.a,p.b))??[];p.observed_forests=g.length;p.observed_reversal=g.some(x=>x.obs<0)&&g.some(x=>x.obs>0);p.fitted_reversal=g.some(x=>x.pred<0)&&g.some(x=>x.pred>0);for(let x of g)observedPairs.push({a:p.a,b:p.b,...x})}
 let pairSummary=[];for(let [k,g] of group(pairs,x=>x.group)){pairSummary.push({group:k,pairs:g.length,wing:avg(g,"wing"),sensory:avg(g,"sensory"),resource:avg(g,"resource"),net:avg(g,"net"),cancellation:avg(g,"cancellation"),opposition:avg(g,"opposition_frac"),geographic_reversals:g.filter(x=>x.reverses_geographically).length,repeated_pairs:g.filter(x=>x.observed_forests>=3).length})}
 // Parent summaries of actual fine-cell metric averages and compact separable SDM tables.
 for(let [parent,g] of group(cells,x=>x.parent)){let a=g[0];parentRows.push({parent,lat:avg(g,"lat"),lon:avg(g,"lon"),canopy:a.canopy,profile:avg(g,"profile"),fine_cells:g.length,n:a.n,...Object.fromEntries(["TV","TVref","deltaTV","plant_diff","upper_mass","wing","sensory","resource","net","cancellation","reverse","resource_sensory_opposition","mean_gap_delta"].map(k=>[k,avg(g,k)]))})}
 let retained=new Set(parentRows.map(x=>x.parent));let Hrows=[];for(let [p,g] of parents)if(retained.has(p))for(let x of g)Hrows.push({parent:p,species:x.species,H:x.H});
 for(let s of ss){let z=ztraits.get(s);speciesRows.push({species:s,plant_fraction:+diet.get(s).dphy_plant/100,AR:+traits.get(s)["aspect.ratio"],PF:+traits.get(s)["peak.f"],alpha:alpha.get(s),q_ref:sig(alpha.get(s)),forests:gS.get(s).length,...Object.fromEntries(keys.flatMap(k=>[[k+"_z",z[k]],[k+"_canopy",z[k]*b[k+"_canopy"]],[k+"_profile",z[k]*b[k+"_profile"]]]))})}
 const eligible=cells.filter(x=>x.n>=5),pp=pairs.filter(x=>x.observed_forests>=3&&x.observed_reversal&&x.reverses_geographically).sort((a,b)=>(b.max-b.min)-(a.max-a.min)).slice(0,6);
 const groups=Array.from(group(eligible,x=>x.canopy>=env.canopy.mean?"tall":"short").entries()).map(([k,g])=>({group:k,n:g.length,...Object.fromEntries(["TV","deltaTV","plant_diff","wing","sensory","resource","net","cancellation","reverse","resource_sensory_opposition"].map(k=>[k,avg(g,k)]))}));
 return {summary:{provenance:prov,sourceFit:fit,refEnvironment:env,inputError,interceptReplay:{iterations:it,residualSD,convergence,forestMean:mean([...gamma.values()])},hull,sourceFineCells:allenv.length,insideHull:insideCount,fineCells:cells.length,cells5:eligible.length,parents:parentRows.length,species:ss.length,incidences:inc,maxMassError:massErr,pairs:pairs.length,pairSummary,geographicReversalPairs:pairs.filter(x=>x.reverses_geographically).length,observedRepeatedPairs:pairs.filter(x=>x.observed_forests>=3).length,observedRepeatedReversals:pairs.filter(x=>x.observed_forests>=3&&x.observed_reversal).length,matchedReversalPairs:pairs.filter(x=>x.observed_forests>=3&&x.observed_reversal&&x.reverses_geographically).length,examples:pp.map(x=>({a:x.a,b:x.b,group:x.group,min:x.min,max:x.max,observed_forests:x.observed_forests,wing:x.wing,sensory:x.sensory,resource:x.resource,cancellation:x.cancellation,observations:po.get(pairKey(x.a,x.b))})),cellMeans:Object.fromEntries(["TV","TVref","deltaTV","wing","sensory","resource","net","cancellation","reverse","resource_sensory_opposition","plant_diff"].map(k=>[k,avg(eligible,k)])),canopyGroups:groups},cells,parentRows,pairs: pairs.map(p=>{let {sumAbs,...q}=p;return q}),speciesRows,Hrows,observedPairs};
}
function csvout(a){let h=[...new Set(a.flatMap(x=>Object.keys(x)))];return h.join(",")+"\n"+a.map(x=>h.map(k=>x[k]==null?"":String(x[k])).join(",")).join("\n")+"\n"}
const prov=[
  {
    "path": "ecological_niche_atlas/neotropical_diversity/analyze.cjs",
    "blob": "857794d6960d265d507a2cdd1c5eb41f32f61280"
  },
  {
    "path": "all_pair_layer_transfer/bat_layer_sdm.nc",
    "blob": "c12bda019154a175907be581927563987136111b"
  },
  {
    "path": "all_pair_layer_transfer/pair_rank/vegetation/map_environment.csv.gz",
    "blob": "97d0133b82bccb891dcffe4468f83765b949e7d3"
  },
  {
    "path": "ecological_niche_atlas/functional_context/summary.json",
    "blob": "e67a412de771dbaab06b89f8247bc9e3eb3bcd53"
  },
  {
    "path": "ecological_niche_atlas/functional_context/matched_interaction_rows.csv",
    "blob": "c2d9bfa67fca3ce8b3f50b7f8a3e7263c64970bb"
  },
  {
    "path": "all_pair_layer_transfer/pair_rank/vegetation/reported_traits.csv",
    "blob": "8a3a615e08a42f15df6baf319bd5393d13d801fa"
  },
  {
    "path": "global_strategy_layers/observed_species_strategy.csv",
    "blob": "cd6ff6b0c3bddb43e74635995e8fe47d1da34c0c"
  },
  {
    "path": "all_pair_layer_transfer/pair_rank/vegetation/sites.csv",
    "blob": "d902450a2400135b86a0cfcc205a988a2d09b7b5"
  },
  {
    "path": "all_pair_layer_transfer/sdm_forest_inputs.csv",
    "blob": "b896c98dd12d178db2e20c13fd8c50f629b41c43"
  },
  {
    "path": "height_sdm/coastline.json",
    "blob": "29ae5aa18c85cc827e28b72418ce0c1459bb8c37"
  }
];const root=path.resolve(__dirname,'../..');const t=prov.map((p,i)=>[1,2].includes(i)?fs.readFileSync(path.join(root,p.path)).toString('base64'):fs.readFileSync(path.join(root,p.path),'utf8'));const r=analyze(t,prov,b64,inflate,decodeNC);fs.writeFileSync(path.join(__dirname,'summary.json'),JSON.stringify(r.summary,null,2)+'\n');for(let [k,n] of Object.entries({cells:'fine_cell_metrics.csv',parentRows:'parent_metrics.csv',pairs:'pair_context.csv',speciesRows:'species_model.csv',Hrows:'parent_H.csv',observedPairs:'observed_pairs.csv'}))fs.writeFileSync(path.join(__dirname,n),csvout(r[k]));
