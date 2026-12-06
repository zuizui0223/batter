function decodeXlsx(b64) {
 const alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/", vals=new Map([...alphabet].map((c,i)=>[c,i]));let b=[],v=0,n=0;
 for(const c of b64.replace(/\s/g,"")){if(c==="=")break;const x=vals.get(c);if(x===undefined)throw Error("b64");v=(v<<6)|x;n+=6;if(n>=8){n-=8;b.push((v>>>n)&255)}}
 b=Uint8Array.from(b);const u16=(p)=>b[p]|b[p+1]<<8,u32=p=>(b[p]|b[p+1]<<8|b[p+2]<<16|b[p+3]<<24)>>>0;
 function inflate(src,expected){
  let pos=0,buf=0,nb=0,out=[];
  function read(k){while(nb<k){if(pos>=src.length)throw Error("short deflate");buf|=src[pos++]<<nb;nb+=8}const x=buf&((1<<k)-1);buf>>>=k;nb-=k;return x}
  function tree(lens){const counts=new Array(16).fill(0),next=new Array(16).fill(0),table=new Map();for(const l of lens)if(l)counts[l]++;let c=0;for(let l=1;l<=15;l++){c=(c+counts[l-1])<<1;next[l]=c}for(let i=0;i<lens.length;i++){const l=lens[i];if(l){let val=next[l]++,rev=0;for(let k=0;k<l;k++)rev=(rev<<1)|((val>>k)&1);table.set(l+":"+rev,i)}}return table}
  function sym(t){let x=0;for(let l=1;l<=15;l++){x|=read(1)<<(l-1);const s=t.get(l+":"+x);if(s!==undefined)return s}throw Error("huffman invalid")}
  const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
  let fin;do{fin=read(1);const type=read(2);if(type===0){read(nb%8);const l=read(16),nl=read(16);if((l^nl)!==65535)throw Error("stored len");for(let i=0;i<l;i++)out.push(read(8));continue}let lt,dt;
   if(type===1){lt=tree(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));dt=tree(new Array(32).fill(5))}
   else if(type===2){const hl=read(5)+257,hd=read(5)+1,hc=read(4)+4,order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15],cl=new Array(19).fill(0);for(let i=0;i<hc;i++)cl[order[i]]=read(3);const ct=tree(cl),lens=[];while(lens.length<hl+hd){const s=sym(ct);if(s<16)lens.push(s);else{let k=s===16?read(2)+3:s===17?read(3)+3:read(7)+11,val=s===16?lens[lens.length-1]:0;if(val===undefined)throw Error("repeat");while(k--)lens.push(val)}}if(lens.length!==hl+hd)throw Error("lens");lt=tree(lens.slice(0,hl));dt=tree(lens.slice(hl))}
   else throw Error("reserved deflate");while(true){const s=sym(lt);if(s<256){out.push(s);continue}if(s===256)break;const j=s-257;if(j>=lb.length)throw Error("len");const l=lb[j]+read(le[j]),d=sym(dt);if(d>=db.length)throw Error("dist");const dist=db[d]+read(de[d]);if(dist>out.length)throw Error("backref");for(let k=0;k<l;k++)out.push(out[out.length-dist]);if(out.length>expected)throw Error("size overflow")}
  }while(!fin);if(out.length!==expected)throw Error("size mismatch "+out.length+" "+expected);return Uint8Array.from(out)
 }
 const utf8=a=>{let s="";for(let i=0;i<a.length;){let c=a[i++];if(c<128)s+=String.fromCharCode(c);else{let n=c<224?1:c<240?2:3,x=c&((1<<(6-n))-1);for(let j=0;j<n;j++)x=(x<<6)|(a[i++]&63);s+=String.fromCodePoint(x)}}return s};
 function crc(a){let c=0xffffffff;for(const x of a){c^=x;for(let k=0;k<8;k++)c=(c>>>1)^((c&1)?0xedb88320:0)}return (c^0xffffffff)>>>0}
 let end=b.length-22;while(end>=0&&u32(end)!==0x06054b50)end--;if(end<0)throw Error("no zip directory");let p=u32(end+16),files={};const count=u16(end+10);
 for(let i=0;i<count;i++){if(u32(p)!==0x02014b50)throw Error("central header");const method=u16(p+10),checksum=u32(p+16),compressed=u32(p+20),size=u32(p+24),namelen=u16(p+28),extra=u16(p+30),comment=u16(p+32),loc=u32(p+42),name=utf8(b.slice(p+46,p+46+namelen));if(u32(loc)!==0x04034b50)throw Error("local header");const start=loc+30+u16(loc+26)+u16(loc+28);const src=b.slice(start,start+compressed),data=method===0?src:method===8?inflate(src,size):(()=>{throw Error("zip method")})();if(data.length!==size||crc(data)!==checksum)throw Error("CRC "+name);files[name]=utf8(data);p+=46+namelen+extra+comment}
 const unesc=s=>s.replace(/&(#x[\da-fA-F]+|#\d+|amp|lt|gt|quot|apos);/g,(_,x)=>x[0]==="#"?String.fromCodePoint(x[1]==="x"?parseInt(x.slice(2),16):+x.slice(1)):({amp:"&",lt:"<",gt:">",quot:'"',apos:"'"}[x]));
 const strs=[...(files["xl/sharedStrings.xml"]||"").matchAll(/<si(?:\s[^>]*)?>([\s\S]*?)<\/si>/g)].map(m=>[...m[1].matchAll(/<t(?:\s[^>]*)?>([\s\S]*?)<\/t>/g)].map(x=>unesc(x[1])).join(""));
 const sheets={};for(const [name,xml] of Object.entries(files).filter(([k])=>/^xl\/worksheets\/sheet\d+\.xml$/.test(k))){
  const rows=[];for(const m of xml.matchAll(/<row(?:\s[^>]*)?>([\s\S]*?)<\/row>/g)){const row={};for(const c of m[1].matchAll(/<c\b([^>]*?)(?:\/>|>([\s\S]*?)<\/c>)/g)){const addr=c[1].match(/\br="([A-Z]+)\d+"/)?.[1],t=c[1].match(/\bt="([^"]+)"/)?.[1],v=c[2]?.match(/<v>([\s\S]*?)<\/v>/)?.[1];if(!addr)throw Error("cell addr");if(v!==undefined)row[addr]=t==="s"?strs[+v]:t==="str"?unesc(v):t==="b"?v==="1":Number(v);else if(t==="inlineStr")row[addr]=[...(c[2]||"").matchAll(/<t(?:\s[^>]*)?>([\s\S]*?)<\/t>/g)].map(x=>unesc(x[1])).join("")}if(Object.keys(row).length)rows.push(row)}sheets[name]=rows
 }
 return {sheets,memberCount:count,workbook:files["xl/workbook.xml"],sharedStringCount:strs.length};
}
