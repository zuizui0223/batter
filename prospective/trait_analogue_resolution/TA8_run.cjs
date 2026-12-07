const fs=require('fs'),crypto=require('crypto');
function b64(s){let acc=0,n=0,b=[];const a="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";for(const c of s){const v=a.indexOf(c);if(v<0)continue;acc=(acc<<6)|v;n+=6;if(n>=8){n-=8;b.push((acc>>>n)&255)}}return Uint8Array.from(b)}
function inflate(src,size){let bit=0,out=new Uint8Array(size),p=0;const rd=n=>{let v=0;for(let i=0;i<n;i++,bit++){if(bit>=src.length*8)throw Error("end");v|=((src[bit>>3]>>(bit&7))&1)<<i}return v};function huff(ls){let count=Array(16).fill(0),next=Array(16).fill(0),m=new Map;for(let l of ls)if(l)count[l]++;let code=0;for(let l=1;l<=15;l++){code=(code+count[l-1])<<1;next[l]=code}ls.forEach((l,s)=>{if(!l)return;let c=next[l]++,r=0;for(let i=0;i<l;i++)r=(r<<1)|((c>>i)&1);m.set((1<<l)|r,s)});return ()=>{let c=0;for(let l=1;l<=15;l++){c|=rd(1)<<(l-1);let s=m.get((1<<l)|c);if(s!==undefined)return s}throw Error("huff")}}const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];let last;do{last=rd(1);let typ=rd(2);if(typ===0){bit=(bit+7)&~7;let n=rd(16),check=rd(16);if((n^check)!==65535)throw Error("stored");for(let i=0;i<n;i++)out[p++]=rd(8);continue}let lit,dist;if(typ===1){lit=huff(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));dist=huff(Array(32).fill(5))}else if(typ===2){let nl=rd(5)+257,nd=rd(5)+1,nc=rd(4)+4,order=[16,17,18,0,8,7,9,6,10,5,11,4,10,5];order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];let cl=Array(19).fill(0);for(let i=0;i<nc;i++)cl[order[i]]=rd(3);let ch=huff(cl),ls=[];while(ls.length<nl+nd){let s=ch();if(s<=15)ls.push(s);else{let k=s===16?rd(2)+3:s===17?rd(3)+3:rd(7)+11,val=s===16?ls.at(-1):0;while(k--)ls.push(val)}}if(ls.length!==nl+nd)throw Error("length");lit=huff(ls.slice(0,nl));dist=huff(ls.slice(nl))}else throw Error("type");while(true){let s=lit();if(s<256)out[p++]=s;else if(s===256)break;else{let i=s-257,n=lb[i]+rd(le[i]),d=dist(),back=db[d]+rd(de[d]);if(back>p||p+n>size)throw Error("distance");while(n--){out[p]=out[p-back];p++}}}}while(!last);if(p!==size)throw Error("size "+p+" "+size);return out}
function unzip(b){let v=new DataView(b.buffer,b.byteOffset,b.byteLength),u16=i=>v.getUint16(i,true),u32=i=>v.getUint32(i,true),end=b.length-22;while(end>=0&&u32(end)!==0x06054b50)end--;if(end<0)throw Error("zip");let p=u32(end+16),o={};for(let i=0;i<u16(end+10);i++){if(u32(p)!==0x02014b50)throw Error("central");let method=u16(p+10),crc=u32(p+16),c=u32(p+20),size=u32(p+24),nl=u16(p+28),el=u16(p+30),cl=u16(p+32),off=u32(p+42),name=String.fromCharCode(...b.slice(p+46,p+46+nl));if(u32(off)!==0x04034b50)throw Error("local");let start=off+30+u16(off+26)+u16(off+28),raw=b.slice(start,start+c),d=method===8?inflate(raw,size):method===0?raw:null;if(!d||d.length!==size)throw Error("zip length");let z=0xffffffff;for(let x of d){z^=x;for(let k=0;k<8;k++)z=(z>>>1)^((z&1)?0xedb88320:0)}if(((z^0xffffffff)>>>0)!==crc)throw Error("CRC "+name);o[name]=d;p+=46+nl+el+cl}return o}
function npy(a){let v=new DataView(a.buffer,a.byteOffset,a.byteLength);if(a[0]!==147||String.fromCharCode(...a.slice(1,6))!=="NUMPY")throw Error("npy");let major=a[6],h0=major===1?10:12,n=major===1?v.getUint16(8,true):v.getUint32(8,true),h=String.fromCharCode(...a.slice(h0,h0+n)),off=h0+n,descr=h.match(/'descr':\s*'([^']+)'/)[1],shape=h.match(/'shape':\s*\(([^)]*)\)/)[1].split(",").map(x=>x.trim()).filter(Boolean).map(Number);if(!h.includes("'fortran_order': False"))throw Error("fortran");let get;if(descr==="<f8")get=i=>v.getFloat64(off+8*i,true);else if(descr==="<f4")get=i=>v.getFloat32(off+4*i,true);else if(descr==="<i8")get=i=>Number(v.getBigInt64(off+8*i,true));else if(descr==="<i4")get=i=>v.getInt32(off+4*i,true);else if(descr.startsWith("<U")){let w=+descr.slice(2);get=i=>{let s="";for(let j=0;j<w;j++){let z=v.getUint32(off+4*(w*i+j),true);if(z)s+=String.fromCodePoint(z)}return s}}else if(descr.startsWith("|S")){let w=+descr.slice(2);get=i=>String.fromCharCode(...a.slice(off+i*w,off+(i+1)*w)).replace(/\0+$/,"")}else throw Error("dtype "+descr);return {descr,shape,get}}
function analyze(input,arrays,targetResult,oldLedger,newLedger,strategyText,highLedger){
 const I=JSON.parse(input), T=JSON.parse(targetResult), L=JSON.parse(oldLedger), N=JSON.parse(newLedger).strict.ledger,H=JSON.parse(highLedger).strict.ledger;
 const sum=a=>a.reduce((s,x)=>s+x,0),avg=a=>a.length?sum(a)/a.length:null,uniq=a=>[...new Set(a)],gb=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return [...m.entries()]},check=(x,m)=>{if(!x)throw Error(m)},gen=s=>s.split("_")[0],pair=r=>[r.a,r.b].sort().join("|"),key=r=>[r.f,r.c,r.a,r.b].join("|");
 const rows=(s)=>{let [h,...q]=s.trim().split(/\r?\n/).map(x=>x.split(","));return q.map(x=>{check(x.length===h.length,"CSV");return Object.fromEntries(h.map((k,i)=>[k,x[i]]))})};
 const ms=["P","W","D","A","J","B","C"],contrasts=[["BW","W","B"],["CA","A","C"],["DW","W","D"],["JA","A","J"]],gkeys=contrasts.flatMap(([k])=>["sign_"+k,"mae_"+k]);
 const traits=[...I.traits,...T.primary.source.target_traits],tr=new Map(traits.map(x=>[x.species,x])),stRows=rows(strategyText),sm=new Map(stRows.map(x=>[x.species,x]));
 check(L.length===550&&N.length===257&&H.length===104&&tr.size===35&&sm.size===stRows.length,"roster");
 const valid=x=>!!x&&Number(x.adult_mass_g)>0&&["A","Ar","S","G","M","W","U"].includes(x.foraging_stratum)&&["dphy_plant","dphy_vertebrate","dphy_invertebrate"].every(k=>x[k]!==""&&Number.isFinite(+x[k])&&+x[k]>=0)&&Math.abs(+x.dphy_plant+(+x.dphy_vertebrate)+(+x.dphy_invertebrate)-100)<1e-8&&["False","True"].includes(x.split_source);
 const profile=x=>[x.foraging_stratum,+x.dphy_plant,+x.dphy_vertebrate,+x.dphy_invertebrate].join("|");
 const ann=traits.map(t=>{let x=sm.get(t.species);return {species:t.species,valid:valid(x),entry:x||null}});
 const names=arrays["names.npy"],ages=arrays["ages_ma.npy"],len=names.shape[0],ni=new Map(Array.from({length:len},(_,i)=>[names.get(i),i]));
 check(len===126&&ages.shape.join(",")==="20,126,126"&&traits.every(t=>ni.has(t.species)),"tree");
 const age=(a,b)=>avg(Array.from({length:20},(_,k)=>ages.get(k*len*len+ni.get(a)*len+ni.get(b))));
 const sd=k=>{let v=I.traits.map(t=>Math.log(t[k])),m=avg(v);return Math.sqrt(avg(v.map(x=>(x-m)**2)))},sc=[sd("AR"),sd("PF")];
 const ci=new Map(I.rows.map(x=>[[x.forest,x.condition,x.species].join("|"),x])),high=new Set(H.map(key));
 const acc=(y,p)=>Math.abs(y)<1e-12||Math.abs(p)<1e-12?.5:+(Math.sign(y)===Math.sign(p));
 const annotate=(r,which)=>{let a=tr.get(r.a),b=tr.get(r.b),sa=sm.get(r.a),sb=sm.get(r.b),ok=valid(sa)&&valid(sb);
 let nA=which==="old"?ci.get([r.f,r.c,r.a].join("|")):null,nB=which==="old"?ci.get([r.f,r.c,r.b].join("|")):null;
 if(which==="old")check(nA&&nB,"missing count");let countA=which==="old"?nA.low+nA.high:r.a_low+r.a_high,countB=which==="old"?nB.low+nB.high:r.b_low+r.b_high;
 if(which==="new")check((countA>=10&&countB>=10)===high.has(key(r)),"nested high count");
 let out={panel:which,a:r.a,b:r.b,f:r.f,c:r.c,y:r.y,pred:r.pred,nA:countA,nB:countB,pair:pair(r),age:age(r.a,r.b),FLgap:Math.abs(Math.log(a.FL/b.FL)),coarse:Math.hypot(Math.log(a.AR/b.AR)/sc[0],Math.log(a.PF/b.PF)/sc[1])/Math.SQRT2,same_genus:gen(r.a)===gen(r.b),same_family:ok?sa.family===sb.family:null,valid:ok,split:ok&&(sa.split_source==="True"||sb.split_source==="True"),category:!ok?"unknown":profile(sa)===profile(sb)?"exact":sa.foraging_stratum===sb.foraging_stratum?"same_substrate":"different_substrate"};
 out.metric={gap:Math.abs(r.y),age:out.age,FLgap:out.FLgap,coarse:out.coarse};
 for(let m of ms){out.metric["sign_"+m]=acc(r.y,r.pred[m]);out.metric["mae_"+m]=Math.abs(r.y-r.pred[m]);}
 for(let [k,a,b] of contrasts){out.metric["sign_"+k]=out.metric["sign_"+b]-out.metric["sign_"+a];out.metric["mae_"+k]=out.metric["mae_"+a]-out.metric["mae_"+b];}
 return out;};
 let old=L.map(r=>annotate(r,"old")),novel=N.map(r=>annotate(r,"new")),metrics=["gap","age","FLgap","coarse",...ms.flatMap(m=>["sign_"+m,"mae_"+m]),...gkeys];
 function aggregate(g){return Object.fromEntries(metrics.map(k=>[k,avg(g.map(x=>x.metric[k]))]));}
 function nested(g,ks){if(!ks.length)return aggregate(g);let v=gb(g,ks[0]).map(([_,r])=>nested(r,ks.slice(1)));return Object.fromEntries(metrics.map(k=>[k,avg(v.map(x=>x[k]))]));}
 function support(g){return {rows:g.length,forests:uniq(g.map(r=>r.f)).length,pairs:uniq(g.map(r=>r.pair)).length,species:uniq(g.flatMap(r=>[r.a,r.b])).length,focals:uniq(g.map(r=>r.a)).length};}
 const orient=(g,which)=>which==="old"?g.flatMap(r=>[r,{...r,a:r.b,b:r.a}]):g;
 function summary(g,which){let s=support(g);if(!g.length)return s;let by_f=gb(g,r=>r.f).map(([f,h])=>({f,n:h.length,pairs:uniq(h.map(x=>x.pair)).length,...nested(h,[r=>r.c])}));let forest=nested(g,[r=>r.f,r=>r.c]);let by_focal=gb(orient(g,which),r=>r.a).map(([species,h])=>({species,genus:gen(species),n:h.length,forests:uniq(h.map(r=>r.f)).length,...nested(h,[r=>r.f,r=>r.c])}));let by_genus=gb(by_focal,r=>r.genus).map(([genus,h])=>({genus,n:h.length,...Object.fromEntries(metrics.map(k=>[k,avg(h.map(r=>r[k]))]))}));let focal=Object.fromEntries(metrics.map(k=>[k,avg(by_focal.map(r=>r[k]))])),genus=Object.fromEntries(metrics.map(k=>[k,avg(by_genus.map(r=>r[k]))]));let loo=by_f.map(r=>({omit:r.f,...Object.fromEntries(gkeys.map(k=>[k,avg(by_f.filter(x=>x.f!==r.f).map(x=>x[k]))]))}));let positive=Object.fromEntries(gkeys.map(k=>[k,by_f.filter(x=>x[k]>1e-12).length]));let gate=s.forests>=6&&s.pairs>=10&&s.species>=10&&["sign_BW","sign_CA"].every(k=>forest[k]>0&&positive[k]>s.forests/2&&loo.every(x=>x[k]>0));return {...s,forest,pair_equal:nested(g,[r=>r.pair]),focal_equal:focal,genus_equal:genus,by_f,by_focal,by_genus,positive,loo,gate};}
 function matching(g,which,substrateOnly=false){
 let led=[],a={opposite:0,genus:0,family:0,age:0,FL:0,coarse:0};
 for(let [_,z] of gb(orient(g,which),r=>[r.f,r.c,r.a].join("|"))){
  let yes=z.filter(r=>r.category==="exact"),no=z.filter(r=>substrateOnly?r.category==="same_substrate":r.category!=="exact");
  for(let h of yes)for(let l of no){
    a.opposite++;if(h.same_genus!==l.same_genus)continue;a.genus++;if(h.same_family!==l.same_family)continue;a.family++;
    if(Math.abs(Math.log1p(h.age)-Math.log1p(l.age))>Math.log(1.5)+1e-12)continue;a.age++;
    if(Math.abs(h.FLgap-l.FLgap)>.15+1e-12)continue;a.FL++;
    if(Math.abs(h.coarse-l.coarse)>.25+1e-12)continue;a.coarse++;
    led.push({f:h.f,c:h.c,focal:h.a,exact_partner:h.b,other_partner:l.b,same_genus:h.same_genus,same_family:h.same_family,exact:h.metric,other:l.metric,metric:Object.fromEntries(metrics.map(k=>[k,h.metric[k]-l.metric[k]]))});
  }
 }
 let support={n:led.length,forests:uniq(led.map(r=>r.f)).length,focals:uniq(led.map(r=>r.focal)).length,triples:uniq(led.map(r=>[r.focal,r.exact_partner,r.other_partner].join("|"))).length};
 if(!led.length)return{attrition:a,support,gate:false,ledger:led};
 let diff=nested(led,[r=>r.f,r=>r.c,r=>r.focal]);
 let means=Object.fromEntries(["exact","other"].map(k=>[k,nested(led.map(r=>({...r,metric:r[k]})),[r=>r.f,r=>r.c,r=>r.focal])]));
 let by_f=gb(led,r=>r.f).map(([f,h])=>({f,n:h.length,focals:uniq(h.map(r=>r.focal)).length,...nested(h,[r=>r.c,r=>r.focal])}));
 let loo=by_f.map(r=>({omit:r.f,...Object.fromEntries(gkeys.map(k=>[k,avg(by_f.filter(x=>x.f!==r.f).map(x=>x[k]))]))}));
 return{attrition:a,support,diff,means,by_f,loo,support_gate:support.forests>=6&&support.focals>=10&&support.triples>=10,ledger:led};
 }
 let result={},matched={};
 for(let [which,all] of [["old",old],["new",novel]]){
   result[which]={coverage:{all:support(all),missing:support(all.filter(r=>!r.valid)),split:support(all.filter(r=>r.valid&&r.split)),eligible:support(all.filter(r=>r.valid&&!r.split))},scenarios:{}};
   for(let [id,g] of [["primary",all.filter(r=>r.valid&&!r.split)],["include_split",all.filter(r=>r.valid)],["records10",all.filter(r=>r.valid&&!r.split&&r.nA>=10&&r.nB>=10)]]){
      let o={};for(let [k,gg] of [["exact",g.filter(r=>r.category==="exact")],["same_substrate_different_diet",g.filter(r=>r.category==="same_substrate")],["different_substrate",g.filter(r=>r.category==="different_substrate")],["nonexact",g.filter(r=>r.category!=="exact")],["same_substrate_total",g.filter(r=>r.category!=="different_substrate")],["all",g]])o[k]=summary(gg,which);
      result[which].scenarios[id]=o;
   }
   let g=all.filter(r=>r.valid&&!r.split);
   matched[which]={all:matching(g,which),same_substrate:matching(g,which,true)};
 }
 return{source:{strategy_taxa:ann,scale:sc},result,matched,ledger:{old,new:novel}};
}
const a=process.argv.slice(2);if(a.length!==8)throw Error('node TA8_run.cjs input.json ages.npz TA6_RESULT.json TA4_LEDGER.json TA6_LEDGER.json strategy.csv TA6_10.json out.json');const hashes=["5de1ad8d9c84116a60469168f30d7e85d203c71d","f94a6f2547711512d8191e69861d331936bfc12a","0fd906fa3bf820db11bfb5b88957d4490b025fd9","63d354f4c284ddd652ec0b1c258064dbb31b6ebd","8aa4b3bafd988145dc5145d6f4a613b3d72c0da5","cd6ff6b0c3bddb43e74635995e8fe47d1da34c0c","4a6133b1a2de37f622b19cc6b2ca6b509c033017"];const d=a.slice(0,7).map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')!==hashes[i])throw Error('source blob '+i);return b});const arrays=Object.fromEntries(Object.entries(unzip(Uint8Array.from(d[1]))).map(([k,v])=>[k,npy(v)]));fs.writeFileSync(a[7],JSON.stringify(analyze(d[0].toString('utf8'),arrays,...d.slice(2).map(x=>x.toString('utf8'))),null,2)+'\n',{flag:'wx'});
