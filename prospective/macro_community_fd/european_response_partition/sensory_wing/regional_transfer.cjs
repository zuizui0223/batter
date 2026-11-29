/* Reproduce from the archived european_response_partition directory using Node.js. No network. */
const fs = require('node:fs');
function from64(s){const a="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",out=[];let v=0,b=0;for(const c of s){if(c==="=")break;let x=a.indexOf(c);if(x<0)continue;v=(v<<6)|x;b+=6;if(b>=8){b-=8;out.push((v>>b)&255)}}return Uint8Array.from(out)}

function unzipNpz(bytes){
  const dv=new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength),u16=i=>dv.getUint16(i,true),u32=i=>dv.getUint32(i,true);
  let end=bytes.length-22;while(end>=0&&u32(end)!==0x06054b50)end--;if(end<0)throw Error("ZIP EOCD");
  let p=u32(end+16),out={};
  function inflate(src,expected){
    let pos=0,buf=new Uint8Array(expected),n=0;
    function bits(k){let v=0;for(let j=0;j<k;j++,pos++){if((pos>>3)>=src.length)throw Error("deflate EOF");v|=((src[pos>>3]>>(pos&7))&1)<<j}return v}
    function huff(lens){let count=Array(16).fill(0),next=Array(16).fill(0),tables=Array.from({length:16},()=>new Map());for(const l of lens)if(l)count[l]++;let code=0;for(let i=1;i<16;i++){code=(code+count[i-1])<<1;next[i]=code}lens.forEach((l,s)=>{if(l){let c=next[l]++,r=0;for(let i=0;i<l;i++)r=(r<<1)|((c>>i)&1);tables[l].set(r,s)}});return tables}
    function symbol(t){let c=0;for(let i=1;i<16;i++){c|=bits(1)<<(i-1);if(t[i].has(c))return t[i].get(c)}throw Error("bad Huffman code")}
    const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
    let last=0;while(!last){last=bits(1);let type=bits(2),lt,dt;if(type===0){pos=(pos+7)&~7;let len=bits(16),nl=bits(16);if((len^nl)!==65535)throw Error("stored block");for(let i=0;i<len;i++)buf[n++]=bits(8);continue}if(type===1){lt=huff(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));dt=huff(Array(32).fill(5))}else if(type===2){let hlit=bits(5)+257,hdist=bits(5)+1,hclen=bits(4)+4,cl=Array(19).fill(0),ord=[16,17,18,0,8,7,9,6,10,5,11,4,10-0,5-0];ord=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];for(let i=0;i<hclen;i++)cl[ord[i]]=bits(3);let ct=huff(cl),lens=[];while(lens.length<hlit+hdist){let s=symbol(ct);if(s<16)lens.push(s);else{let k=s===16?bits(2)+3:s===17?bits(3)+3:bits(7)+11,v=s===16?lens[lens.length-1]:0;for(let i=0;i<k;i++)lens.push(v)}}if(lens.length!==hlit+hdist)throw Error("bad code lengths");lt=huff(lens.slice(0,hlit));dt=huff(lens.slice(hlit))}else throw Error("deflate type");while(true){let s=symbol(lt);if(s<256){if(n>=expected)throw Error("inflate overflow");buf[n++]=s}else if(s===256)break;else{let j=s-257,len=lb[j]+bits(le[j]),k=symbol(dt),dist=db[k]+bits(de[k]);if(dist>n||n+len>expected)throw Error("invalid LZ");for(let i=0;i<len;i++){buf[n]=buf[n-dist];n++}}}}if(n!==expected)throw Error("inflate length");return buf}
  for(let i=0;i<u16(end+10);i++){if(u32(p)!==0x02014b50)throw Error("central signature");let method=u16(p+10),cl=u32(p+20),ul=u32(p+24),nl=u16(p+28),el=u16(p+30),co=u16(p+32),loc=u32(p+42),name=String.fromCharCode(...bytes.slice(p+46,p+46+nl)),start=loc+30+u16(loc+26)+u16(loc+28);let b=bytes.slice(start,start+cl);out[name]=method===0?b:method===8?inflate(b,ul):null;if(!out[name])throw Error("zip method");p+=46+nl+el+co}return out
}

function npy(b){const v=new DataView(b.buffer,b.byteOffset,b.byteLength);if(String.fromCharCode(...b.slice(1,6))!=="NUMPY")throw Error("npy magic");let hstart=b[6]===1?10:12,hl=b[6]===1?v.getUint16(8,true):v.getUint32(8,true),h=String.fromCharCode(...b.slice(hstart,hstart+hl)),d=h.match(/'descr':\s*'([^']+)'/)[1],shape=h.match(/'shape':\s*\(([^)]*)\)/)[1].split(",").map(x=>x.trim()).filter(Boolean).map(Number),off=hstart+hl,n=shape.reduce((a,x)=>a*x,1),data=[];if(h.includes("'fortran_order': True"))throw Error("Fortran");if(d==="<f8"){for(let i=0;i<n;i++)data.push(v.getFloat64(off+8*i,true))}else if(d.startsWith("<U")){let k=+d.slice(2);for(let i=0;i<n;i++){let s="";for(let j=0;j<k;j++){let c=v.getUint32(off+4*(i*k+j),true);if(c)s+=String.fromCodePoint(c)}data.push(s)}}else if(d==="<i8"){for(let i=0;i<n;i++)data.push(Number(v.getBigInt64(off+8*i,true)))}else throw Error("dtype "+d);return{shape,data}}

function analyze(raw,nm,ma){
  const csv=s=>{let l=s.trim().split(/\r?\n/).map(x=>x.split(","));return l.slice(1).map(r=>Object.fromEntries(l[0].map((k,i)=>[k,r[i]])))};
  const rows=csv(raw["context10/inputs/points.csv"]), wings=Object.fromEntries(csv(raw["traits/traits.csv"]).map(r=>[r.species,r])),calls=Object.fromEntries(csv(raw["sensory_wing/free_flight.csv"]).map(r=>[r.species,r]));
  const fullnames=rows.map(r=>r.species);if(fullnames.length!==10||new Set(fullnames).size!==10||ma.shape.join(",")!=="20,14,14")throw Error("roster or trees");
  const matrices={};for(const reg of ["europe","north"])for(const scheme of ["block","provider"]){let arr=csv(raw[`context10/inputs/${reg}_${scheme}_cov.csv`]);if(arr.map(x=>x.species).join("|")!==fullnames.join("|"))throw Error("covariance alignment");matrices[reg+"_"+scheme]=arr.map(r=>fullnames.map(s=>+r[s]));}
  const mean=a=>a.reduce((s,x)=>s+x,0)/a.length,center=a=>{let m=mean(a);return a.map(x=>x-m)},dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
  function quad(n){let x=[],w=[];for(let i=0;i<n;i++){let z=Math.cos(Math.PI*(i+.75)/(n+.5)),d=0;for(let it=0;it<80;it++){let p=1,q=0;for(let j=1;j<=n;j++){let r=q;q=p;p=((2*j-1)*z*q-(j-1)*r)/j}d=n*(z*p-q)/(z*z-1);let zz=z-p/d;if(Math.abs(zz-z)<1e-15){z=zz;break}z=zz}x.push((1+z)/2);w.push(1/((1-z*z)*d*d))}return{x,w}}
  const mat=(n,m,f)=>Array.from({length:n},(_,i)=>Array.from({length:m},(_,j)=>f(i,j)));
  const mm=(A,B)=>mat(A.length,B[0].length,(i,j)=>A[i].reduce((s,v,k)=>s+v*B[k][j],0)),tr=A=>mat(A[0].length,A.length,(i,j)=>A[j][i]),mv=(A,b)=>A.map(a=>dot(a,b));
  function fit(y,S,K,X,counts){const n=y.length,p=X[0].length,tq=quad(counts[0]),lq=quad(counts[1]),T=mat(n,n,(i,j)=>.01*dot(X[i],X[j])),F=mat(n,n,(i,j)=>S[i][j]+T[i][j]);
    let max=-Infinity,sum=0,ft=Array(n).fill(0),fu=Array(n).fill(0);
    const L=new Float64Array(n*n),z=new Float64Array(n),a=new Float64Array(n),trait=new Float64Array(n),resid=new Float64Array(n);
    for(const tree of K)for(let li=0;li<lq.x.length;li++){const lam=lq.x[li],Q=mat(n,n,(i,j)=>(i===j?1-lam:0)+lam*tree[i][j]);for(let ti=0;ti<tq.x.length;ti++){
      let tau=1.4*tq.x[ti],tau2=tau*tau,logdet=0;for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let val=F[i][j]+tau2*Q[i][j];for(let k=0;k<j;k++)val-=L[i*n+k]*L[j*n+k];if(i===j){if(!(val>0))throw Error("Cholesky");L[i*n+j]=Math.sqrt(val);logdet+=Math.log(L[i*n+j])}else L[i*n+j]=val/L[j*n+j]}
      let ss=0;for(let i=0;i<n;i++){let v=y[i];for(let j=0;j<i;j++)v-=L[i*n+j]*z[j];z[i]=v/L[i*n+i];ss+=z[i]*z[i]}
      for(let i=n-1;i>=0;i--){let v=z[i];for(let j=i+1;j<n;j++)v-=L[j*n+i]*a[j];a[i]=v/L[i*n+i]}
      let lw=Math.log(lq.w[li])+Math.log(tq.w[ti])-0.5*(tau/.1)**2-logdet-.5*ss;let w;if(lw>max){let r=Math.exp(max-lw);sum*=r;for(let i=0;i<n;i++){ft[i]*=r;fu[i]*=r}max=lw;w=1}else w=Math.exp(lw-max);sum+=w;
      for(let i=0;i<n;i++){let v=0,u=0;for(let j=0;j<n;j++){v+=T[i][j]*a[j];u+=Q[i][j]*a[j]}trait[i]=v;resid[i]=tau2*u;ft[i]+=w*v;fu[i]+=w*(v+resid[i])}
    }}
    return{trait:ft.map(x=>x/sum),full:fu.map(x=>x/sum)}
  }
  const models={P:[],W:[0,1],A:[2,3],WA:[0,1,2,3]},output=[],details=[];let maxDiff=0;
  for(const roster of ["all10","core9"]){let ids=rows.map((r,i)=>i).filter(i=>roster==="all10"||rows[i].species!=="Nyctalus leisleri"),names=ids.map(i=>fullnames[i]),n=names.length;let genus=names.map(s=>s.split(" ")[0]),gs=[...new Set(genus)];
    let H=mat(n-1,n,(i,j)=>j<=i?1/Math.sqrt((i+1)*(i+2)):j===i+1?-(i+1)/Math.sqrt((i+1)*(i+2)):0),Ht=tr(H);
    let X=names.map(s=>[wings[s].AR,wings[s].WL,calls[s].peak_khz,calls[s].duration_ms].map(x=>Math.log(+x)));if(X.flat().some(x=>!Number.isFinite(x)))throw Error("missing traits");
    X=tr(tr(X).map(a=>{let c=center(a),sd=Math.sqrt(dot(c,c)/(n-1));return c.map(x=>x/sd)}));let order=names.map(s=>nm.data.indexOf(s));if(order.some(i=>i<0))throw Error("tree name alignment");
    let K=Array.from({length:20},(_,t)=>{let m=mat(n,n,(i,j)=>ma.data[t*196+order[i]*14+order[j]]);for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(!Number.isFinite(m[i][j])||Math.abs(m[i][j]-m[j][i])>1e-8||(i===j&&Math.abs(m[i][j]-1)>1e-8))throw Error("invalid tree")};return mm(mm(H,m),Ht)});
    const mse=(a,b)=>mean(gs.map(g=>mean(a.map((x,i)=>genus[i]===g?(x-b[i])**2:null).filter(x=>x!==null))));
    for(const src of ["europe","north"]){let dst=src==="europe"?"north":"europe",sy=center(ids.map(i=>+rows[i][src])),ty=center(ids.map(i=>+rows[i][dst])),y=mv(H,sy),zero=Array(n).fill(0);
      for(const scheme of ["block","provider"]){let S=mm(mm(H,mat(n,n,(i,j)=>matrices[src+"_"+scheme][ids[i]][ids[j]])),Ht);
        for(const [model,cols] of Object.entries(models)){let xx=mm(H,X.map(r=>cols.map(i=>r[i]))),a=fit(y,S,K,xx,[42,22]),b=fit(y,S,K,xx,[63,33]);let d=Math.max(...a.trait.map((x,i)=>Math.abs(x-b.trait[i])),...a.full.map((x,i)=>Math.abs(x-b.full[i])));maxDiff=Math.max(d,maxDiff);let pred=mv(Ht,b.trait),full=mv(Ht,b.full);output.push({roster,src,dst,scheme,model,trait_mse:mse(pred,ty),full_mse:mse(full,ty),zero_mse:mse(zero,ty),raw_mse:mse(sy,ty),quadrature_max_abs:d});for(let i=0;i<n;i++)details.push({roster,src,dst,scheme,model,species:names[i],source:sy[i],target:ty[i],trait_pred:pred[i],full_pred:full[i]})}
      }
    }
  }
  return{summary:output,predictions:details,max_quadrature_diff:maxDiff};
}
const root=process.argv[2]||'..';
const files=["context10/inputs/points.csv","traits/traits.csv","sensory_wing/free_flight.csv","context10/inputs/europe_block_cov.csv","context10/inputs/europe_provider_cov.csv","context10/inputs/north_block_cov.csv","context10/inputs/north_provider_cov.csv"];
const raw=Object.fromEntries(files.map(p=>[p,fs.readFileSync(root+'/'+p,'utf8')]));
const z=unzipNpz(Uint8Array.from(fs.readFileSync(root+'/traits/phylo_covariance.npz')));
const result=analyze(raw,npy(z['species.npy']),npy(z['matrices.npy']));
fs.writeFileSync(process.argv[3]||'regional_transfer_results.json',JSON.stringify(result,null,2)+'\n');
