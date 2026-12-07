const fs=require('fs'),crypto=require('crypto');
function b64(s){let acc=0,n=0,b=[];const a="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";for(const c of s){const v=a.indexOf(c);if(v<0)continue;acc=(acc<<6)|v;n+=6;if(n>=8){n-=8;b.push((acc>>>n)&255)}}return Uint8Array.from(b)}
function inflate(src,size){let bit=0,out=new Uint8Array(size),p=0;const rd=n=>{let v=0;for(let i=0;i<n;i++,bit++){if(bit>=src.length*8)throw Error("end");v|=((src[bit>>3]>>(bit&7))&1)<<i}return v};function huff(ls){let count=Array(16).fill(0),next=Array(16).fill(0),m=new Map;for(let l of ls)if(l)count[l]++;let code=0;for(let l=1;l<=15;l++){code=(code+count[l-1])<<1;next[l]=code}ls.forEach((l,s)=>{if(!l)return;let c=next[l]++,r=0;for(let i=0;i<l;i++)r=(r<<1)|((c>>i)&1);m.set((1<<l)|r,s)});return ()=>{let c=0;for(let l=1;l<=15;l++){c|=rd(1)<<(l-1);let s=m.get((1<<l)|c);if(s!==undefined)return s}throw Error("huff")}}const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];let last;do{last=rd(1);let typ=rd(2);if(typ===0){bit=(bit+7)&~7;let n=rd(16),check=rd(16);if((n^check)!==65535)throw Error("stored");for(let i=0;i<n;i++)out[p++]=rd(8);continue}let lit,dist;if(typ===1){lit=huff(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));dist=huff(Array(32).fill(5))}else if(typ===2){let nl=rd(5)+257,nd=rd(5)+1,nc=rd(4)+4,order=[16,17,18,0,8,7,9,6,10,5,11,4,10,5];order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];let cl=Array(19).fill(0);for(let i=0;i<nc;i++)cl[order[i]]=rd(3);let ch=huff(cl),ls=[];while(ls.length<nl+nd){let s=ch();if(s<=15)ls.push(s);else{let k=s===16?rd(2)+3:s===17?rd(3)+3:rd(7)+11,val=s===16?ls.at(-1):0;while(k--)ls.push(val)}}if(ls.length!==nl+nd)throw Error("length");lit=huff(ls.slice(0,nl));dist=huff(ls.slice(nl))}else throw Error("type");while(true){let s=lit();if(s<256)out[p++]=s;else if(s===256)break;else{let i=s-257,n=lb[i]+rd(le[i]),d=dist(),back=db[d]+rd(de[d]);if(back>p||p+n>size)throw Error("distance");while(n--){out[p]=out[p-back];p++}}}}while(!last);if(p!==size)throw Error("size "+p+" "+size);return out}
function unzip(b){let v=new DataView(b.buffer,b.byteOffset,b.byteLength),u16=i=>v.getUint16(i,true),u32=i=>v.getUint32(i,true),end=b.length-22;while(end>=0&&u32(end)!==0x06054b50)end--;if(end<0)throw Error("zip");let p=u32(end+16),o={};for(let i=0;i<u16(end+10);i++){if(u32(p)!==0x02014b50)throw Error("central");let method=u16(p+10),crc=u32(p+16),c=u32(p+20),size=u32(p+24),nl=u16(p+28),el=u16(p+30),cl=u16(p+32),off=u32(p+42),name=String.fromCharCode(...b.slice(p+46,p+46+nl));if(u32(off)!==0x04034b50)throw Error("local");let start=off+30+u16(off+26)+u16(off+28),raw=b.slice(start,start+c),d=method===8?inflate(raw,size):method===0?raw:null;if(!d||d.length!==size)throw Error("zip length");let z=0xffffffff;for(let x of d){z^=x;for(let k=0;k<8;k++)z=(z>>>1)^((z&1)?0xedb88320:0)}if(((z^0xffffffff)>>>0)!==crc)throw Error("CRC "+name);o[name]=d;p+=46+nl+el+cl}return o}
function npy(a){let v=new DataView(a.buffer,a.byteOffset,a.byteLength);if(a[0]!==147||String.fromCharCode(...a.slice(1,6))!=="NUMPY")throw Error("npy");let major=a[6],h0=major===1?10:12,n=major===1?v.getUint16(8,true):v.getUint32(8,true),h=String.fromCharCode(...a.slice(h0,h0+n)),off=h0+n,descr=h.match(/'descr':\s*'([^']+)'/)[1],shape=h.match(/'shape':\s*\(([^)]*)\)/)[1].split(",").map(x=>x.trim()).filter(Boolean).map(Number);if(!h.includes("'fortran_order': False"))throw Error("fortran");let get;if(descr==="<f8")get=i=>v.getFloat64(off+8*i,true);else if(descr==="<f4")get=i=>v.getFloat32(off+4*i,true);else if(descr==="<i8")get=i=>Number(v.getBigInt64(off+8*i,true));else if(descr==="<i4")get=i=>v.getInt32(off+4*i,true);else if(descr.startsWith("<U")){let w=+descr.slice(2);get=i=>{let s="";for(let j=0;j<w;j++){let z=v.getUint32(off+4*(w*i+j),true);if(z)s+=String.fromCodePoint(z)}return s}}else if(descr.startsWith("|S")){let w=+descr.slice(2);get=i=>String.fromCharCode(...a.slice(off+i*w,off+(i+1)*w)).replace(/\0+$/,"")}else throw Error("dtype "+descr);return {descr,shape,get}}
function analyze(input,predtext,arrays,field,reported,external,ledgerText,ledger10Text,castillo){const scenario='primary';
 const I=JSON.parse(input),sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,uniq=a=>[...new Set(a)],gb=(a,f)=>{const m=new Map;for(const x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},gen=s=>s.split("_")[0],dot=(a,b)=>sum(a.map((x,i)=>x*b[i])),check=(v,m)=>{if(!v)throw Error(m)},csv=s=>{let [h,...rs]=s.trim().split(/\r?\n/).map(l=>l.split(","));return rs.map((r,i)=>{check(r.length===h.length,"CSV width "+i);return Object.fromEntries(h.map((k,j)=>[k,r[j]]))})};
 const models=["P","W","D","A","J","B","C"],old=I.traits.map(t=>t.species),F=csv(field),T=csv(reported);
 const E=JSON.parse(external),targets=E.candidates.map(t=>t.species);
 check(old.length===29&&targets.length===6&&targets.every(s=>!old.includes(s)),"target roster");
 const novel=E.candidates.map(t=>{
   let q=t.specimens.filter(r=>r.length===9&&r.slice(1).every(v=>Number.isFinite(v)&&v>0));
   if(scenario==="chiroderma_type_omitted"&&t.species==="chiroderma_villosum")q=q.filter(r=>!r[0].includes("Peters"));
   check(q.length>0,"complete specimens");let tr=T.filter(r=>r.species===t.species);
   check(tr.length===1&&+tr[0]["aspect.ratio"]>0&&+tr[0]["peak.f"]>0,"AR/PF "+t.species);
   return {species:t.species,FL:mean(q.map(r=>r[1])),LD3:mean(q.map(r=>sum(r.slice(2,6)))),LD5:mean(q.map(r=>sum(r.slice(6,9)))),AR:+tr[0]["aspect.ratio"],PF:+tr[0]["peak.f"],vouchers:q.length,source:"Husson 1962 p."+t.page,ratio3_individual_mean:mean(q.map(r=>sum(r.slice(2,6))/r[1])),ratio5_individual_mean:mean(q.map(r=>sum(r.slice(6,9))/r[1]))};
 });
 const traits=[...I.traits,...novel],sp=traits.map(t=>t.species),ix=new Map(sp.map((s,i)=>[s,i])),sites=new Map(I.sites.map(s=>[s.forest,s]));
 const nn=arrays["names.npy"],ages=arrays["ages_ma.npy"],draw=arrays["draw_indices.npy"],N=nn.shape[0],names=Array.from({length:N},(_,i)=>nn.get(i)),ai=new Map(names.map((x,i)=>[x,i]));check(ages.shape.join(",")===[20,N,N].join(",")&&draw.shape[0]===20&&N===126&&ai.size===N&&sp.every(s=>ai.has(s)),"npz schema/names "+JSON.stringify({shape:ages.shape,N,targets:targets.map(s=>[s,ai.get(s)])}));
 let maxA=Array.from({length:20},(_,k)=>{let max=0;for(let j=0;j<N*N;j++){let v=ages.get(k*N*N+j);check(Number.isFinite(v)&&v>=0,"age value");if(v>max)max=v}return max});
 let K=sp.map(s=>sp.map(t=>mean(maxA.map((a,k)=>1-ages.get(k*N*N+ai.get(s)*N+ai.get(t))/a))));
 let audit={old_K_error:0,diagonal_error:0,symmetry_error:0,max_cholesky_error:0,max_normal_residual:0,max_prediction_replay_error:0,replayed_predictions:0,solves:0};
 for(let i=0;i<sp.length;i++)for(let j=0;j<sp.length;j++){audit.symmetry_error=Math.max(audit.symmetry_error,Math.abs(K[i][j]-K[j][i]));if(i===j)audit.diagonal_error=Math.max(audit.diagonal_error,Math.abs(K[i][j]-1));if(i<29&&j<29)audit.old_K_error=Math.max(audit.old_K_error,Math.abs(K[i][j]-I.K_triangle[Math.max(i,j)][Math.min(i,j)]))}
 check(audit.old_K_error<1e-10&&audit.symmetry_error<1e-10&&audit.diagonal_error<1e-10,"kernel "+JSON.stringify(audit));
 function chol(A){let L=A.map(r=>Array(r.length).fill(0));for(let i=0;i<A.length;i++)for(let j=0;j<=i;j++){let v=A[i][j];for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];if(i===j){check(v>0,"nonPD");L[i][j]=Math.sqrt(v)}else L[i][j]=v/L[j][j]}return L}
 let L=chol(K);for(let i=0;i<K.length;i++)for(let j=0;j<K.length;j++)audit.max_cholesky_error=Math.max(audit.max_cholesky_error,Math.abs(dot(L[i],L[j])-K[i][j]));
 function solve(A,b){let L0=chol(A),n=b.length,t=Array(n).fill(0),x=Array(n).fill(0);for(let i=0;i<n;i++){let v=b[i];for(let k=0;k<i;k++)v-=L0[i][k]*t[k];t[i]=v/L0[i][i]}for(let i=n-1;i>=0;i--){let v=t[i];for(let k=i+1;k<n;k++)v-=L0[k][i]*x[k];x[i]=v/L0[i][i]}for(let i=0;i<n;i++)audit.max_normal_residual=Math.max(audit.max_normal_residual,Math.abs(dot(A[i],x)-b[i]));audit.solves++;return x}
 const raw=new Map(traits.map(t=>[t.species,[Math.log(t.FL),Math.log(t.PF),Math.log(t.AR),Math.log(t.LD3/t.FL),Math.log(t.LD5/t.FL)]]));
 const logodds=r=>Math.log((+r.high+.5)/(+r.low+.5));
 let donors=[];for(let [key,g] of gb(I.rows,r=>r.forest+"|"+r.condition)){g=g.filter(r=>r.low+r.high>=5).slice().sort((a,b)=>a.species.localeCompare(b.species));check(uniq(g.map(r=>r.species)).length===g.length,"duplicates");for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){let a=g[i],b=g[j];check(a.effort_ratio===b.effort_ratio,"donor effort");donors.push({a:a.species,b:b.species,f:a.forest,c:a.condition,y:logodds(a)-logodds(b)})}}
 check(donors.length===550,"donor count");
 const stats=a=>{let m=mean(a);return[m,Math.sqrt(mean(a.map(x=>(x-m)**2)))||1]},z=(x,s)=>(x-s[0])/s[1],cache=new Map;
 function fit(f,genera,mode){let key=[mode,f,...genera].join("|");if(cache.has(key))return cache.get(key);let train=donors.filter(r=>r.f!==f&&(mode!=="strict"||(!genera.includes(gen(r.a))&&!genera.includes(gen(r.b))))),spp=uniq(train.flatMap(r=>[r.a,r.b])),fs=uniq(train.map(r=>r.f)),gs=uniq(spp.map(gen)),support={forests:fs.length,species:spp.length,genera:gs.length,pairs:train.length};
 if(fs.length<5||spp.length<8||gs.length<5||train.length<20){let x={support,stopped:true};cache.set(key,x);return x}
 let ts=raw.get(spp[0]).map((_,i)=>stats(spp.map(s=>raw.get(s)[i]))),cs=stats(fs.map(f=>sites.get(f).canopy)),ps=stats(fs.map(f=>sites.get(f).profile)),scaled=new Map(sp.map(s=>[s,raw.get(s).map((x,i)=>z(x,ts[i]))]));
 function vec(s,h,p,m,override){let [fl,pf,ar,d3,d5]=override||scaled.get(s),u=z(h,cs),v=z(p,ps),x=[...L[ix.get(s)],fl,pf,pf*u];if(["W","A","B","C"].includes(m))x.push(ar,ar*u);if(["D","J","B","C"].includes(m))x.push(d3,d5,d3*u,d5*u);if(["A","J","C"].includes(m))x.push(pf*v);return x}
 function feat(r,m,override){let site=sites.get(r.f),a=vec(r.a,site.canopy,site.profile,m,override),b=vec(r.b,site.canopy,site.profile,m);return a.map((x,i)=>x-b[i])}
 let wg=new Map;for(let [f,g] of gb(train,r=>r.f)){let c=gb(g,r=>r.c);for(let h of c.values())for(let r of h)wg.set(r,1/(c.size*h.length))}check(Math.abs(sum([...wg.values()])-fs.length)<1e-10,"weights");
 let coef={};for(let m of models){let n=feat(train[0],m).length,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j))),b=Array(n).fill(0);for(let r of train){let x=feat(r,m),w=wg.get(r);for(let i=0;i<n;i++){b[i]+=w*x[i]*r.y;for(let j=0;j<=i;j++){let v=w*x[i]*x[j];A[i][j]+=v;if(i!==j)A[j][i]+=v}}}coef[m]=solve(A,b)}
 let o={support,stopped:false,predict:r=>Object.fromEntries(models.map(m=>[m,dot(feat(r,m),coef[m])])),predictVariant:(r,t,ratioOnly)=>{let v=raw.get(r.a).slice();if(!ratioOnly)v[0]=Math.log(t.FL);v[3]=Math.log(t.LD3/t.FL);v[4]=Math.log(t.LD5/t.FL);let ov=v.map((x,i)=>z(x,ts[i]));return Object.fromEntries(models.map(m=>[m,dot(feat(r,m,ov),coef[m])]))}};cache.set(key,o);return o;
 }
 let prev=csv(predtext).filter(r=>r.scenario==="primary"&&r.split==="strict");
 // Replay one deterministic archived row per forest to verify the changed kernel basis and implementation.
 for(let [f,g] of gb(prev,r=>r.forest)){let r=g[0],gs=uniq([gen(r.a),gen(r.b)]).sort(),ff=fit(f,gs,"strict");check(!ff.stopped,"old replay support");let y=ff.predict({a:r.a,b:r.b,f:r.forest,c:r.condition});for(let m of ["P","W","D","A","J"]){audit.max_prediction_replay_error=Math.max(audit.max_prediction_replay_error,Math.abs(y[m]-Number(r[m])));audit.replayed_predictions++}}
 check(audit.max_prediction_replay_error<1e-9,"old prediction replay "+audit.max_prediction_replay_error);


 const acc=(y,p)=>Math.abs(y)<1e-12||Math.abs(p)<1e-12?.5:+(Math.sign(y)===Math.sign(p));
 const primary=JSON.parse(ledgerText).strict.ledger, high=JSON.parse(ledger10Text).strict.ledger;
 check(primary.length===257&&high.length===104,"ledger sizes");
 const key=r=>[r.a,r.b,r.f,r.c].join("|"), hi=new Map(high.map(r=>[key(r),r]));
 let maxReplay=0,maxHigh=0,replayN=0;let ledger=primary.map(r=>{let f=fit(r.f,uniq([gen(r.a),gen(r.b)]).sort(),"strict");check(!f.stopped,"support");let p=f.predict(r);for(let m of models){maxReplay=Math.max(maxReplay,Math.abs(p[m]-r.pred[m]));replayN++;if(hi.has(key(r)))maxHigh=Math.max(maxHigh,Math.abs(p[m]-hi.get(key(r)).pred[m]));}return {...r,high:hi.has(key(r)),fit:f}});
 check(maxReplay<1e-9&&maxHigh<1e-9&&ledger.filter(r=>r.high).length===104,"replay");
 const stats2=rows=>{
   if(!rows.length)return null;
   const by=[...gb(rows,r=>r.f)].map(([forest,g])=>{
     const cond=[...gb(g,r=>r.c).values()],metric=f=>mean(cond.map(h=>mean(h.map(f))));
     let sign=Object.fromEntries(models.map(m=>[m,metric(r=>acc(r.y,r.pred[m]))])),mae=Object.fromEntries(models.map(m=>[m,metric(r=>Math.abs(r.y-r.pred[m]))]));
     return {forest,n:g.length,sign,mae};
   });
   let sign=Object.fromEntries(models.map(m=>[m,mean(by.map(x=>x.sign[m]))])),mae=Object.fromEntries(models.map(m=>[m,mean(by.map(x=>x.mae[m]))]));
   return {n:rows.length,forests:by.length,sign,mae,sign_BW:sign.B-sign.W,sign_CA:sign.C-sign.A,mae_BW:mae.W-mae.B,mae_CA:mae.A-mae.C};
 };
 const summarize=q=>{let keys=["sign_BW","sign_CA","mae_BW","mae_CA"],out={n:q.length};for(let k of keys){out[k]=mean(q.map(x=>x[k]));}out.positive=Object.fromEntries(keys.map(k=>[k,q.filter(x=>x[k]>1e-12).length]));out.omission_positive=Object.fromEntries(keys.map(k=>[k,q.length>1&&q.every((_,i)=>mean(q.filter((_,ii)=>ii!==i).map(x=>x[k]))>1e-12)]));return out;};
 const csv2=csv(castillo),altmap={dermanura_cinerea:"artibeus_cinereus",lonchophylla_thomasi:"hsunycteris_thomasi"};
 const traitsFor=rs=>({FL:mean(rs.map(x=>x[1])),LD3:mean(rs.map(x=>sum(x.slice(2,6)))),LD5:mean(rs.map(x=>sum(x.slice(6,9))))});
 let per=[],variantLedger=[];
 for(let t of E.candidates){
   const r=ledger.filter(x=>x.a===t.species),q=t.specimens;
   check(q.every(x=>x.length===9&&x.slice(1).every(v=>v>0)),"morph schema");
   let base=traitsFor(q),variants=[{id:"mean",type:"baseline",trait:base}];
   for(let i=0;i<q.length;i++){
     variants.push({id:"individual_"+i,type:"individual",voucher:q[i][0],trait:traitsFor([q[i]])});
     if(q.length>=2)variants.push({id:"omit_"+i,type:"leave_one",voucher:q[i][0],trait:traitsFor(q.filter((_,ii)=>ii!==i))});
   }
   if(altmap[t.species]){let a=csv2.filter(x=>x.species===altmap[t.species]);check(a.length===1&&a[0].flag==="ok","alternate");variants.push({id:"castillo_nominal",type:"alternate",literal:a[0].species,vouchers:+a[0].n,trait:{FL:+a[0].FL,LD3:+a[0].LD3,LD5:+a[0].LD5}});}
   let records=[];
   for(let v of variants)for(let ratioOnly of [false,true]){
     let scored=r.map(row=>{let pred=row.fit.predictVariant(row,v.trait,ratioOnly);if(v.type==="baseline")for(let m of models)check(Math.abs(pred[m]-row.pred[m])<1e-9,"mean replay");if(ratioOnly)for(let m of ["P","W","A"])check(Math.abs(pred[m]-row.pred[m])<1e-9,"ratio-only baseline");return {a:row.a,b:row.b,f:row.f,c:row.c,y:row.y,high:row.high,pred}});
     records.push({...v,ratioOnly,all:stats2(scored),high:stats2(scored.filter(x=>x.high))});variantLedger.push({species:t.species,id:v.id,ratioOnly,rows:scored});
   }
   per.push({species:t.species,vouchers:q.length,base,variants:records});
 }
 function combinations(items,idx=0,current=[],out=[]){if(idx===items.length){out.push(current);return out}for(let x of items[idx])combinations(items,idx+1,[...current,x],out);return out}
 let ensemble={};for(let set of ["all","high"])for(let ratioOnly of [false,true])for(let type of ["individual","leave_one"]){
   let selected=per.filter(p=>p.variants[0][set]!==null),choices=selected.map(p=>{let vs=p.variants.filter(v=>v.type===type&&v.ratioOnly===ratioOnly);if(!vs.length)vs=p.variants.filter(v=>v.type==="baseline"&&v.ratioOnly===ratioOnly);return vs.map(v=>({species:p.species,id:v.id,...v[set]}))});
   let combos=combinations(choices).map(x=>({ids:x.map(v=>v.id),...summarize(x)})),metrics=["sign_BW","sign_CA","mae_BW","mae_CA"],ranges=Object.fromEntries(metrics.map(k=>[k,{min:Math.min(...combos.map(x=>x[k])),max:Math.max(...combos.map(x=>x[k])),mean:mean(combos.map(x=>x[k]))}]));
   ensemble[set+"_"+(ratioOnly?"ratios":"full")+"_"+type]={n:combos.length,targets:selected.length,ranges,both_positive:combos.filter(x=>x.sign_BW>0&&x.sign_CA>0).length,ordinal_pattern:combos.filter(x=>x.sign_BW>0&&x.sign_CA>0&&x.positive.sign_BW>x.n/2&&x.positive.sign_CA>x.n/2&&x.omission_positive.sign_BW&&x.omission_positive.sign_CA).length,combos};
 }
 let baseSummary={all:summarize(per.map(p=>p.variants[0].all)),high:summarize(per.map(p=>p.variants[0].high).filter(Boolean))};
 return {audit:{...audit,maxReplay,maxHigh,replayN},source:{donors:550,targets:6,primary_pairs:257,high_pairs:104},baseSummary,per,ensemble,variantLedger};
}
const a=process.argv.slice(2);if(a.length!==10)throw Error('node TA7_run.cjs input.json held.csv ages.npz inventory.csv traits.csv morphology.json ledger.json ledger10.json castillo.csv out.json');const hashes=["5de1ad8d9c84116a60469168f30d7e85d203c71d","122577c4f0f65e45568d033a4d8043d8f64fa980","f94a6f2547711512d8191e69861d331936bfc12a","e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d","8a3a615e08a42f15df6baf319bd5393d13d801fa","bfce300c34ff00f1eb2e2c86c69be94e80200367","8aa4b3bafd988145dc5145d6f4a613b3d72c0da5","4a6133b1a2de37f622b19cc6b2ca6b509c033017","dad26417db5402ef2dbfe41e6e4da4d38b3e62e6"];const d=a.slice(0,9).map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')!==hashes[i])throw Error('source blob '+i);return b});const arrays=Object.fromEntries(Object.entries(unzip(Uint8Array.from(d[2]))).map(([k,v])=>[k,npy(v)]));fs.writeFileSync(a[9],JSON.stringify(analyze(d[0].toString('utf8'),d[1].toString('utf8'),arrays,...d.slice(3).map(x=>x.toString('utf8'))),null,2)+'\n',{flag:'wx'});
