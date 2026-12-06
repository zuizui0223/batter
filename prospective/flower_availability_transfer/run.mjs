// Node.js 18+; node run.mjs <original author source directory> <new output directory>
import fs from 'node:fs';import path from 'node:path';import crypto from 'node:crypto';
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
function analyze(raw,decodeXlsx){
 const ck=(ok,msg)=>{if(!ok)throw Error(msg)},sum=a=>a.reduce((x,y)=>x+y,0),avg=a=>a.length?sum(a)/a.length:null,U=a=>[...new Set(a)],key=(...x)=>JSON.stringify(x),norm=a=>{const s=sum(a);ck(s>0,"normalizer");return a.map(x=>x/s)},eps=1e-12;
 const seasons=[["dry","EFG"],["dry-wet","HIJ"],["wet","KLA"],["wet-dry","BCD"]];
 const aliases={"BAU":{"plant":["BauGoy","BauHol","BauRuf"],"network":["Bgoy","Bholo","Brufa","Bruf"]},"HYM":{"plant":["HymSti","HymCou"],"network":["Hstig","Hcou"]},"PSE":{"plant":["PseTom","PseLon"],"network":["Ptom","Plon"]},"CAR":{"plant":["CarBra"],"network":["Cbra"]},"MER":{"plant":["MerTom"],"network":["Mtom"]},"MIM":{"plant":["MimSet"],"network":["Mset"]},"PSI":{"plant":["PsiRob"],"network":["Prob"]},"LAM":{"plant":["LamTer"],"network":["Lter"]},"HIP":{"plant":["HipGla","HipGlau"],"network":["Hglau"]},"LAF":{"plant":["LafPac"],"network":["Lpac"]},"JUS":{"plant":["JusSp"],"network":[]},"IPO":{"plant":["IpoPro"],"network":["Ipro"]},"LUE":{"plant":["LueGra"],"network":[]}};
 const plantMap=new Map(),netMap=new Map();for(const [g,a] of Object.entries(aliases)){for(const p of a.plant){ck(!plantMap.has(p.toLowerCase()),"plant alias duplicate");plantMap.set(p.toLowerCase(),g)}for(const p of a.network){ck(!netMap.has(p.toLowerCase()),"network alias duplicate");netMap.set(p.toLowerCase(),g)}}
 const decoded=decodeXlsx(raw["plant_phenology.xlsx"]),sheet=decoded.sheets["xl/worksheets/sheet1.xml"];ck(sheet.length===205&&sheet[0].A==="species"&&sheet[0].B==="month"&&sheet[0].C==="abundance","sheet shape");
 const monthRows=sheet.slice(1).map(x=>({plant_code:x.A,month:x.B,abundance:x.C,group:plantMap.get(x.A.toLowerCase())}));
 ck(monthRows.every(x=>x.group&&typeof x.month==="string"&&/^[A-L]$/.test(x.month)&&Number.isInteger(x.abundance)&&x.abundance>=0),"plant row");
 ck(U(monthRows.map(x=>x.plant_code)).length===17&&U(monthRows.map(x=>key(x.plant_code,x.month))).length===204,"plant month completeness");
 for(const p of U(monthRows.map(x=>x.plant_code)))ck(monthRows.filter(x=>x.plant_code===p).length===12,"month completeness");
 const roster=Object.keys(aliases),availability=[],aMap=new Map();
 for(const [s,months] of seasons)for(const g of roster){const rows=monthRows.filter(x=>x.group===g&&months.includes(x.month)),A=sum(rows.map(x=>x.abundance));ck(rows.length>0&&rows.length%3===0,"missing availability");availability.push({season:s,group:g,months,monitored_species:U(rows.map(x=>x.plant_code)).join("|"),source_rows:rows.length,flowering_individual_count_sum:A});aMap.set(key(s,g),A)}
 const netLong=[],networkAudit=[],netTotals=new Map(),rawTotals=new Map(),allBats=new Set(),unmatchedCodes=new Set();
 for(const [s] of seasons){const lines=raw[s+".txt"].trimEnd().split(/\r?\n/),h=lines.shift().split("\t");ck(h[0]===""&&U(h.slice(1)).length===h.length-1,"network header "+s);const seen=new Set();let tot=0,matched=0;
  for(const line of lines){const cells=line.split("\t");ck(cells.length===h.length,"network width "+s);const b=cells[0];ck(!seen.has(b)&&b,"duplicate bat "+s);seen.add(b);allBats.add(b);let rt=0;
   for(let j=1;j<cells.length;j++){const c=Number(cells[j]),code=h[j],g=netMap.get(code.toLowerCase());ck(cells[j]!==""&&Number.isInteger(c)&&c>=0,"network count");rt+=c;tot+=c;if(g){matched+=c;const k=key(s,b,g);netTotals.set(k,(netTotals.get(k)||0)+c)}else unmatchedCodes.add(code);netLong.push({season:s,bat:b,source_column:code,group:g??"",recorded_count:c,matched:!!g})}
   rawTotals.set(key(s,b),rt);
  }
  networkAudit.push({season:s,bat_rows:seen.size,plant_columns:h.length-1,total_recorded_links:tot,matched_panel_links:matched,unmatched_links:tot-matched,matched_fraction:matched/tot});
 }
 const bats=[...allBats].sort();
 const getY=(s,b,g)=>netTotals.get(key(s,b,g))||0;
 for(const [s] of seasons){const row=networkAudit.find(x=>x.season===s);ck(sum(bats.flatMap(b=>roster.map(g=>getY(s,b,g))))===row.matched_panel_links,"matched conservation");ck(sum(bats.map(b=>rawTotals.get(key(s,b))||0))===row.total_recorded_links,"raw conservation")}
 const completePanel=seasons.flatMap(([s])=>bats.flatMap(b=>roster.map(g=>({season:s,bat:b,group:g,recorded_links:getY(s,b,g),flowering_individual_count_sum:aMap.get(key(s,g)),original_bat_row_present:rawTotals.has(key(s,b)),raw_bat_season_total:rawTotals.get(key(s,b))??null}))));
 const zeroAvailPositive=completePanel.filter(x=>x.recorded_links>0&&x.flowering_individual_count_sum===0);
 const sets=[["full_13",roster],["strict_7",roster.filter(x=>!["MER","MIM","HIP","IPO","JUS","LUE"].includes(x))]];
 const metrics=[],eligibility=[],predictions=[],summaries=[],folds=[],byBat=[];
 function run(panelName,panel,alpha){
   const gN=panel.length,fs=new Map(seasons.map(([s])=>[s,norm(panel.map(g=>aMap.get(key(s,g))+alpha))])),ys=(s,b)=>panel.map(g=>getY(s,b,g)),count=(s,b)=>sum(ys(s,b));
   function training(s,b,other){
    let y=new Array(gN).fill(0),e=new Array(gN).fill(0),nt=0,contexts=[];
    for(const [t] of seasons){if(s===t)continue;const bb=other?bats.filter(x=>x!==b):[b],r=panel.map(g=>sum(bb.map(x=>getY(t,x,g)))),n=sum(r);
      if(n>0)contexts.push(t);nt+=n;for(let j=0;j<gN;j++){y[j]+=r[j];e[j]+=n*fs.get(t)[j]}
    }
    return {n:nt,counts:y,proportions:norm(y.map(x=>x+alpha)),exposure:nt?e.map(x=>x/nt):null,contexts:contexts.join("|")};
   }
   function loss(y,p){const n=sum(y),q=y.map(x=>x/n);ck(n>0&&p.every(x=>x>0)&&Math.abs(sum(p)-1)<1e-10,"invalid probability");return {CE:-sum(q.map((x,i)=>x*Math.log(p[i]))),H2:0.5*sum(q.map((x,i)=>(Math.sqrt(x)-Math.sqrt(p[i]))**2))}}
   const rr=[];
   for(const [s] of seasons)for(const b of bats){const y=ys(s,b),n=sum(y),st=training(s,b,false),pt=training(s,b,true);const eligible=n>0&&st.n>0&&pt.n>0;const why=!n?"no_held_panel_links":!st.n?"no_focal_train_panel_links":!pt.n?"no_other_train_panel_links":"eligible";
    eligibility.push({panel:panelName,alpha,season:s,bat:b,raw_held_count:rawTotals.get(key(s,b))??0,held_count:n,focal_train_count:st.n,other_train_count:pt.n,focal_train_seasons:st.contexts,other_train_seasons:pt.contexts,eligible,reason:why,eligible_min3:eligible&&n>=3&&st.n>=3});
    if(!eligible)continue;const f=fs.get(s);
    const models={U:new Array(gN).fill(1/gN),A:f,S:st.proportions,P:pt.proportions,SA:norm(st.proportions.map((x,i)=>x*f[i]/st.exposure[i])),PA:norm(pt.proportions.map((x,i)=>x*f[i]/pt.exposure[i]))};
    const row={panel:panelName,alpha,season:s,bat:b,held_count:n,train_count:st.n,raw_held_count:rawTotals.get(key(s,b)),eligible_min3:n>=3&&st.n>=3};
    for(const [m,p] of Object.entries(models)){const l=loss(y,p);row[m+"_CE"]=l.CE;row[m+"_H2"]=l.H2;for(let j=0;j<gN;j++)predictions.push({panel:panelName,alpha,season:s,bat:b,model:m,group:panel[j],held_count:y[j],observed_fraction:y[j]/n,probability:p[j],held_availability:f[j],focal_training_count:st.counts[j],focal_training_exposure:st.exposure[j],other_training_count:pt.counts[j],other_training_exposure:pt.exposure[j]})}
    rr.push(row);metrics.push(row);
   }
   const names=["U","A","S","P","SA","PA"],comparisons=[["S","SA"],["P","PA"],["PA","SA"],["A","SA"],["P","S"]];
   for(const [subset,rows] of [["all",rr],["min3",rr.filter(x=>x.eligible_min3)]]){
    const present=U(rows.map(x=>x.season));if(!rows.length){summaries.push({panel:panelName,alpha,subset,status:"NO_SUPPORT",bat_season_rows:0});continue}
    function summarize(xs,kind,omitted=null){
      if(!xs.length)return null;const ss=U(xs.map(x=>x.season));const w=kind==="equal_season_bat"?xs.map(x=>1/(ss.length*xs.filter(z=>z.season===x.season).length)):xs.map(x=>x.held_count/sum(xs.map(z=>z.held_count)));
      const row={panel:panelName,alpha,subset,weighting:kind,omitted,bat_season_rows:xs.length,bats:U(xs.map(x=>x.bat)).length,seasons:ss.length,held_links:sum(xs.map(x=>x.held_count)),raw_held_links:sum(xs.map(x=>x.raw_held_count))};
      ck(Math.abs(sum(w)-1)<1e-10,"weights");
      for(const m of names)for(const score of ["CE","H2"])row[m+"_"+score]=sum(xs.map((x,i)=>w[i]*x[m+"_"+score]));
      for(const [a,b] of comparisons)for(const score of ["CE","H2"])row[a+"_minus_"+b+"_"+score]=row[a+"_"+score]-row[b+"_"+score];
      row.SA_gain_relative_CE=(row.S_CE-row.SA_CE)/row.S_CE;return row
    }
    for(const w of ["equal_season_bat","count_weighted"])summaries.push(summarize(rows,w));
    for(const [s] of seasons){const x=rows.filter(z=>z.season===s);const fo=summarize(x,"equal_season_bat");folds.push(fo?{...fo,season:s}:{panel:panelName,alpha,subset,season:s,status:"NO_SUPPORT",bat_season_rows:0});const omit=summarize(rows.filter(z=>z.season!==s),"equal_season_bat",s);if(omit)summaries.push(omit)}
    for(const b of U(rows.map(x=>x.bat))){const x=rows.filter(z=>z.bat===b),v=summarize(x,"equal_season_bat");byBat.push({...v,bat:b})}
   }
 }
 for(const [name,panel] of sets)for(const alpha of [.5,1,.1])run(name,panel,alpha);
 const primary=summaries.find(x=>x.panel==="full_13"&&x.alpha===.5&&x.subset==="all"&&x.weighting==="equal_season_bat"&&x.omitted===null);
 ck(primary&&primary.seasons===4,"primary held-season support");
 return {result:{status:"LOCAL_HELD_SEASON_CALIBRATION_DESCRIPTIVE",source:{workbook_rows:monthRows.length,monitored_plants:U(monthRows.map(x=>x.plant_code)).length,groups:roster.length,network_total:sum(networkAudit.map(x=>x.total_recorded_links)),matched_panel_total:sum(networkAudit.map(x=>x.matched_panel_links)),network_bats:bats.length,regions:1,unmatched_codes:[...unmatchedCodes].sort(),zero_availability_positive_cells:zeroAvailPositive.length,zero_availability_positive_links:sum(zeroAvailPositive.map(x=>x.recorded_links)),decoder_verified_zip_members:decoded.memberCount},networkAudit,primary,all_main:summaries.filter(x=>x.omitted===null),primary_folds:folds.filter(x=>x.panel==="full_13"&&x.alpha===.5&&x.subset==="all"),primary_bats:byBat.filter(x=>x.panel==="full_13"&&x.alpha===.5&&x.subset==="all"),primary_omit:summaries.filter(x=>x.panel==="full_13"&&x.alpha===.5&&x.subset==="all"&&x.omitted!==null),limits:["One campaign, four seasonal windows, not independent regions or annual replications.","Pollen-associated records, not nectar consumption or full diets. Plant availability is monitored flowering individual counts.","Operational code crosswalk, grouped Bauhinia/Hymenaea/Pseudobombax; uncertain aliases excluded in fixed sensitivity.","Predictions conditional on held and training observed links in monitored panel; missing source plant availability not zero, zeros within recorded tables only.","No causal preference, height inference, macro SDM validation or new significance test. Other seasons used, not forward-in-time forecasts."]},tables:{"month_availability.csv":monthRows,"season_availability.csv":availability,"source_network_cells.csv":netLong,"network_audit.csv":networkAudit,"panel_cells.csv":completePanel,"zero_availability_positive.csv":zeroAvailPositive,"support.csv":eligibility,"unit_scores.csv":metrics,"predictions.csv":predictions,"summary.csv":summaries,"fold_scores.csv":folds,"bat_scores.csv":byBat}};
}
function toCSV(xs){if(!xs.length)return "";const h=[...new Set(xs.flatMap(Object.keys))],e=x=>'"'+String(x??"").replaceAll('"','""')+'"';return h.map(e).join(",")+"\n"+xs.map(x=>h.map(k=>e(x[k])).join(",")).join("\n")+"\n"}
const [root,out]=process.argv.slice(2);if(!root||!out)throw Error('input/output dirs required');const specs=[["plant_phenology.xlsx","98c21a85b88245d9029ead674a03aa59c1f07a28","base64"],["dry.txt","fbf8ed9bd11a607cccf57057b719bf971f3f2a7b","utf-8"],["dry-wet.txt","e8f616eed9ce204643a3bc7a0aab2d480f504850","utf-8"],["wet.txt","c0079f51b65e2fbfcc376b72f618e5fa7e19f24f","utf-8"],["wet-dry.txt","c76cea506aa8826f46713a66c6443a324f0dd973","utf-8"]];const raw={};for(const [n,sha,enc] of specs){const b=fs.readFileSync(path.join(root,n));const h=crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\x00','utf8')).update(b).digest('hex');if(h!==sha)throw Error('source blob mismatch '+n+' '+h);raw[n]=b.toString(enc)}const r=analyze(raw,decodeXlsx);fs.mkdirSync(out,{recursive:true});for(const [n,xs] of Object.entries(r.tables))fs.writeFileSync(path.join(out,n),toCSV(xs),{flag:'wx'});fs.writeFileSync(path.join(out,'result.json'),JSON.stringify(r.result,null,2)+'\n',{flag:'wx'});
