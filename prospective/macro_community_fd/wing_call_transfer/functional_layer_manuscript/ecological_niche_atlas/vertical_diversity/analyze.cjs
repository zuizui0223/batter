// Rebuild from parent directory sources: node analyze.cjs
const fs=require('node:fs'),path=require('node:path');
function b64(s){let acc=0,n=0,b=[];const a="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";for(const c of s){const v=a.indexOf(c);if(v<0)continue;acc=(acc<<6)|v;n+=6;if(n>=8){n-=8;b.push((acc>>n)&255)}}return Uint8Array.from(b)}

function inflate(src,size){let bit=0,out=new Uint8Array(size),p=0;const rd=n=>{let v=0;for(let i=0;i<n;i++,bit++){if(bit>=src.length*8)throw Error("end");v|=((src[bit>>3]>>(bit&7))&1)<<i}return v};function huff(ls){let count=Array(16).fill(0),next=Array(16).fill(0),m=new Map;for(let l of ls)if(l)count[l]++;let code=0;for(let l=1;l<=15;l++){code=(code+count[l-1])<<1;next[l]=code}ls.forEach((l,s)=>{if(!l)return;let c=next[l]++,r=0;for(let i=0;i<l;i++)r=(r<<1)|((c>>i)&1);m.set((1<<l)|r,s)});return ()=>{let c=0;for(let l=1;l<=15;l++){c|=rd(1)<<(l-1);let s=m.get((1<<l)|c);if(s!==undefined)return s}throw Error("huff")}}const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];let last;do{last=rd(1);let typ=rd(2);if(typ===0){bit=(bit+7)&~7;let n=rd(16),check=rd(16);if((n^check)!==65535)throw Error("stored");for(let i=0;i<n;i++)out[p++]=rd(8);continue}let lit,dist;if(typ===1){lit=huff(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));dist=huff(Array(32).fill(5))}else if(typ===2){let nl=rd(5)+257,nd=rd(5)+1,nc=rd(4)+4,order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15],cl=Array(19).fill(0);for(let i=0;i<nc;i++)cl[order[i]]=rd(3);let ch=huff(cl),ls=[];while(ls.length<nl+nd){let s=ch();if(s<=15)ls.push(s);else{let k=s===16?rd(2)+3:s===17?rd(3)+3:rd(7)+11;let val=s===16?ls.at(-1):0;while(k--)ls.push(val)}}if(ls.length!==nl+nd)throw Error("length");lit=huff(ls.slice(0,nl));dist=huff(ls.slice(nl))}else throw Error("type");while(true){let s=lit();if(s<256)out[p++]=s;else if(s===256)break;else{let i=s-257,n=lb[i]+rd(le[i]),d=dist(),back=db[d]+rd(de[d]);if(back>p||p+n>size)throw Error("distance");while(n--){out[p]=out[p-back];p++}}}}while(!last);if(p!==size)throw Error("size "+p+" "+size);return out}

function unzip(a){let v=new DataView(a.buffer),i=0,o={};while(i+4<=a.length&&v.getUint32(i,true)===0x04034b50){let method=v.getUint16(i+8,true),crc=v.getUint32(i+14,true),c=v.getUint32(i+18,true),u=v.getUint32(i+22,true),nl=v.getUint16(i+26,true),el=v.getUint16(i+28,true),name=String.fromCharCode(...a.slice(i+30,i+30+nl));if(c===4294967295){u=Number(v.getBigUint64(i+30+nl+4,true));c=Number(v.getBigUint64(i+30+nl+12,true))}let raw=a.slice(i+30+nl+el,i+30+nl+el+c),d=method===8?inflate(raw,u):raw;let z=0xffffffff;for(let b of d){z^=b;for(let j=0;j<8;j++)z=(z>>>1)^((z&1)?0xedb88320:0)}if(((z^0xffffffff)>>>0)!==crc)throw Error("CRC "+name);o[name]=d;i+=30+nl+el+c}return o}

function npy(a){let v=new DataView(a.buffer),n=v.getUint16(8,true),h=String.fromCharCode(...a.slice(10,10+n)),off=10+n;let d=h.match(/'descr':\s*'([^']+)'/)[1],shape=h.match(/'shape':\s*\(([^)]*)\)/)[1].split(",").map(x=>x.trim()).filter(Boolean).map(Number),N=shape.reduce((a,b)=>a*b,1);let get;if(d==="<f4")get=i=>v.getFloat32(off+4*i,true);else if(d==="<f8")get=i=>v.getFloat64(off+8*i,true);else if(d==="|b1"||d==="|u1")get=i=>v.getUint8(off+i);else if(d.startsWith("<U")){let w=+d.slice(2);get=i=>{let s="";for(let j=0;j<w;j++){let c=v.getUint32(off+4*(w*i+j),true);if(c)s+=String.fromCodePoint(c)}return s}}else throw Error("npy dtype "+d);return {d,shape,N,get}}


function readTree(raw,unzip,npy){let z=unzip(raw),n=npy(z["names.npy"]),a=npy(z["ages_ma.npy"]),N=n.N;return {names:Array.from({length:N},(_,i)=>n.get(i)),ages:Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>2*Array.from({length:a.shape[0]},(_,k)=>a.get(k*N*N+i*N+j)).reduce((a,b)=>a+b,0)/a.shape[0])),draws:a.shape[0]}}
function analysis(txt,tree,provenance){
const csv=s=>{let l=s.trim().split(/\r?\n/),h=l.shift().split(",");return l.map(x=>{let v=x.split(",");if(v.length!==h.length)throw Error("CSV columns");return Object.fromEntries(h.map((k,i)=>[k,v[i]]))})},[raw,tr,st,coords,vegetation,cells]=txt.slice(0,6).map(csv),con=csv(txt[8]),{names,ages,draws}=tree;
const mapBy=(a,k)=>new Map(a.map(x=>[x[k],x])),tm=mapBy(tr,"species"),sm=mapBy(st,"species"),cm=mapBy(con,"species"),xy=mapBy(coords,"forest"),vg=mapBy(vegetation,"forest"),si=new Map(names.map((s,i)=>[s,i]));
const num=x=>x!==""&&x!=null&&Number.isFinite(+x)?+x:null,finite=x=>Number.isFinite(x),mean=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null,group=(a,f)=>{let m=new Map();for(const x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
const specs={wing:["AR","WL_N_m2"],call:["PF","duration","Band"],diet:["dphy_plant","dphy_vertebrate","dphy_invertebrate"],fineARPF:["aspect.ratio","peak.f"]};
let scales={},zt={};for(let [block,keys] of Object.entries(specs)){let source=block==="diet"?sm:block==="fineARPF"?cm:tm,data=names.map(s=>({s,v:keys.map(k=>{let x=num(source.get(s)?.[k]);return block==="diet"?x===null?null:x/100:x>0?Math.log(x):null})})).filter(x=>x.v.every(finite));let mu=keys.map((k,j)=>mean(data.map(x=>x.v[j]))),sd=mu.map((m,j)=>Math.sqrt(mean(data.map(x=>(x.v[j]-m)**2))));zt[block]=new Map(data.map(x=>[x.s,x.v.map((v,j)=>sd[j]>1e-12?(v-mu[j])/sd[j]:0)]));scales[block]={n:data.length,axes:keys,mean:mu,sd}}
let closure=0;const id=(a,b)=>+(a!==b),phy=(a,b)=>ages[si.get(a)][si.get(b)],fd=b=>(a,c)=>zt[b].get(a).reduce((s,v,i)=>s+(v-zt[b].get(c)[i])**2,0);
function part(g,d){if(g.length<2)return null;const den=g.reduce((s,x)=>s+x.w,0),w=g.map(x=>x.w/den),m=w.reduce((s,x,i)=>s+x*g[i].q,0);if(!(m>1e-12&&m<1-1e-12))return null;let u=g.map((x,i)=>w[i]*x.q/m),l=g.map((x,i)=>w[i]*(1-x.q)/(1-m)),Q=0,U=0,L=0,C=0;for(let i=0;i<g.length;i++)for(let j=0;j<g.length;j++){let a=d(g[i].species,g[j].species);if(!finite(a))throw Error("missing distance");Q+=w[i]*w[j]*a;U+=u[i]*u[j]*a;L+=l[i]*l[j]*a;C+=u[i]*l[j]*a}let B=m*(1-m)*(2*C-U-L),err=Math.abs(Q-((1-m)*L+m*U+B));closure=Math.max(closure,err);if(err>1e-7||B<-1e-7)throw Error("Rao closure");return {Q,B,f:Q>1e-12?Math.max(0,B)/Q:null,m,tv:.5*u.reduce((s,x,i)=>s+Math.abs(x-l[i]),0)}}
function read(g){let i=part(g,id),p=part(g,phy),o={n:g.length,upper_mass:i?.m??null,species_TV:i?.tv??null,species_f:i?.f??null,phy_Q:p?.Q??null,phy_between:p?.B??null,phy_f:p?.f??null,phy_minus_species_f:p&&i?p.f-i.f:null};for(const b of Object.keys(specs)){let v=g.filter(x=>zt[b].has(x.species)),r=part(v,fd(b)),s=part(v,id);Object.assign(o,{[b+"_n"]:v.length,[b+"_Q"]:r?.Q??null,[b+"_between"]:r?.B??null,[b+"_f"]:r?.f??null,[b+"_species_f"]:s?.f??null})}let k=g.filter(x=>zt.wing.has(x.species)&&zt.call.has(x.species));o.common_wing_call_n=k.length;o.common_wing_f=part(k,fd("wing"))?.f??null;o.common_call_f=part(k,fd("call"))?.f??null;let d=g.filter(x=>num(sm.get(x.species)?.dphy_plant)!==null),up=d.reduce((s,x)=>s+x.w*x.q,0),lo=d.reduce((s,x)=>s+x.w*(1-x.q),0);o.plant_n=d.length;o.plant_upper_minus_lower=up>0&&lo>0?d.reduce((s,x)=>s+x.w*x.q*num(sm.get(x.species).dphy_plant)/100,0)/up-d.reduce((s,x)=>s+x.w*(1-x.q)*num(sm.get(x.species).dphy_plant)/100,0)/lo:null;return o}
let rows=raw.filter(x=>!/pedras/i.test(x.forest)&&x.tree_match==="True"&&+x.records>=5&&+x.effort_ratio>0).map(x=>{let n=Math.min(+x.records,30),h=n*+x.high/+x.records+.5,l=n*+x.low/+x.records+.5;return {...x,w:1,q:h/+x.effort_ratio/(h/+x.effort_ratio+l)}});
let panels=Array.from(group(rows,x=>[x.method,x.forest,x.condition].join("|")).values()).filter(g=>g.length>=2),observed=panels.map(g=>({method:g[0].method,forest:g[0].forest,condition:g[0].condition,...read(g)}));const cols=Object.keys(observed[0]).slice(3);
let forests=Array.from(group(observed,x=>x.method+"|"+x.forest).values()).map(g=>{let f=g[0].forest;return {method:g[0].method,forest:f,conditions:g.length,lat:num(xy.get(f)?.lat),lon:num(xy.get(f)?.lon),canopy:num(xy.get(f)?.canopy),gedi_profile:num(vg.get(f)?.profile),...Object.fromEntries(cols.map(k=>[k,mean(g.map(x=>x[k]).filter(finite))]))}});
let metrics=["species_TV","species_f","phy_Q","phy_between","phy_f","phy_minus_species_f","wing_Q","wing_between","wing_f","call_Q","call_between","call_f","diet_f","fineARPF_f","common_wing_f","common_call_f","plant_upper_minus_lower"];
function support(k){return k.startsWith("common_")?"common_wing_call_n":k==="plant_upper_minus_lower"?"plant_n":["wing","call","diet","fineARPF"].find(p=>k.startsWith(p+"_"))?k.split("_")[0]+"_n":"n"}
function stat(a){return{n:a.length,mean:mean(a),min:a.length?Math.min(...a):null,max:a.length?Math.max(...a):null}}
const summarize=(g,min=2)=>Object.fromEntries(metrics.map(k=>[k,stat(g.filter(x=>finite(x[k])&&x[support(k)]>=min).map(x=>x[k]))]));
function rank(a){let s=a.map((v,i)=>[v,i]).sort((x,y)=>x[0]-y[0]),r=[];for(let i=0;i<s.length;){let j=i+1;while(j<s.length&&s[j][0]===s[i][0])j++;for(let k=i;k<j;k++)r[s[k][1]]=(i+j-1)/2;i=j}return r}
function cor(a,b){let am=mean(a),bm=mean(b),s=a.reduce((t,x,i)=>t+(x-am)*(b[i]-bm),0),v=Math.sqrt(a.reduce((t,x)=>t+(x-am)**2,0)*b.reduce((t,x)=>t+(x-bm)**2,0));return v>0?s/v:null}
function corr(g,x,y){let a=g.filter(r=>finite(r[x])&&finite(r[y]));return{n:a.length,rho:a.length>=3?cor(rank(a.map(r=>r[x])),rank(a.map(r=>r[y]))):null}}
let geoObs=Object.fromEntries(["canopy","gedi_profile","lat"].map(k=>[k,Object.fromEntries(["species_TV","phy_f","fineARPF_f","plant_upper_minus_lower"].map(y=>[y,corr(forests.filter(x=>x.method==="capture"&&(y!=="fineARPF_f"||x.fineARPF_n>=5)),k,y)]))]));
let maxMass=0;for(let x of cells){if(!si.has(x.species))throw Error("map tree mismatch");maxMass=Math.max(maxMass,Math.abs(+x.H-+x.lower_QBM-+x.upper_QBM))}
let byCell=Array.from(group(cells,x=>x.cell_id).values()),map=byCell.map(g=>{let x=g[0],v=g.map(z=>({species:z.species,q:+z.q_upper,w:+z.H})),a=read(v),b=read(v.map(z=>({...z,w:1})));return{cell_id:+x.cell_id,row:+x.row,col:+x.col,lon:+x.longitude,lat:+x.latitude,canopy:+x.mean_canopy_m,wood:+x.woody_fraction,weak_one_forest_species:g.filter(z=>+z.forest_count===1).length,roster:v.map(z=>z.species).sort().join(";"),...a,equal_species_phy_f:b.phy_f,equal_species_phy_between:b.phy_between,equal_species_TV:b.species_TV}});
let primary=map.filter(x=>x.n>=5);let geoMap=Object.fromEntries(["canopy","lat","n"].map(k=>[k,Object.fromEntries(["species_TV","phy_f","phy_Q","phy_between","wing_f","wing_Q","wing_between","call_f","call_Q","call_between","equal_species_phy_f"].map(y=>[y,corr(primary.filter(x=>x[support(y)]>=5||y.startsWith("equal_")),k,y)]))]));
let rosters=Array.from(group(primary,x=>x.roster).values());let decomp={};for(let key of ["phy_f","phy_between","species_TV"]){let y=mean(primary.map(x=>x[key])),ss=primary.reduce((s,x)=>s+(x[key]-y)**2,0),within=rosters.reduce((s,g)=>{let m=mean(g.map(x=>x[key]));return s+g.reduce((t,x)=>t+(x[key]-m)**2,0)},0);decomp[key]={roster_count:rosters.length,between_roster_fraction:1-within/ss}}
let bands=Array.from(group(primary,x=>x.lat<45?"35–<45N":x.lat<55?"45–<55N":x.lat<65?"55–<65N":"65N+").entries()).map(([band,g])=>({band,cells:g.length,mean_n:mean(g.map(x=>x.n)),weak_species_mean:mean(g.map(x=>x.weak_one_forest_species)),...Object.fromEntries(["species_TV","phy_f","phy_Q","phy_between","wing_f","wing_Q","wing_between","call_f","call_Q","call_between","equal_species_phy_f"].map(k=>[k,mean(g.filter(x=>finite(x[k])&&(x[support(k)]>=5||k.startsWith("equal_"))).map(x=>x[k]))]))})).sort((a,b)=>a.band.localeCompare(b.band));
let mapSpecies=Array.from(group(cells,x=>x.species).values()).map(g=>({species:g[0].species,q:+g[0].q_upper,forest_count:+g[0].forest_count,cells:g.length,mean_lat:mean(g.map(x=>+x.latitude))})).sort((a,b)=>a.q-b.q);
return {summary:{sourceCommit:"adbcd08317153571d4889d2d2942e9e10d93462e",provenance,treeDraws:draws,treeSpecies:names.length,traitScales:scales,observed:{panels:observed.length,forestMethods:forests.length,uniqueForests:new Set(forests.map(x=>x.forest)).size,capture:summarize(forests.filter(x=>x.method==="capture")),acoustic:summarize(forests.filter(x=>x.method==="acoustic")),capture5:summarize(forests.filter(x=>x.method==="capture"),5),acoustic5:summarize(forests.filter(x=>x.method==="acoustic"),5),geo:geoObs},map:{inputSpeciesCells:cells.length,cells:map.length,atLeast2:map.filter(x=>x.n>=2).length,atLeast5:primary.length,summary:summarize(primary,5),geo:geoMap,roster_decomposition:decomp,latitude_bands:bands,species:mapSpecies,maxMassError:maxMass},maxRaoClosure:closure},observed,forests,map,bands,mapSpecies}
}
function csvout(rows){let keys=Object.keys(rows[0]);return keys.join(",")+"\n"+rows.map(x=>keys.map(k=>x[k]===null||x[k]===undefined?"":String(x[k])).join(",")).join("\n")+"\n"}
function svgMap(map,coast){let panels=[["species_TV","Species composition dissimilarity",0,0.7,"n"],["phy_f","Between-layer phylogenetic fraction",0,0.25,"n"],["wing_f","Between-layer wing fraction",0,0.45,"wing_n"],["call_f","Between-layer acoustic fraction",0,0.45,"call_n"]];let a=['<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="730" viewBox="0 0 1080 730">','<rect width="1080" height="730" fill="white"/>','<g font-family="Arial,sans-serif" fill="#222">','<text x="30" y="27" font-size="19" font-weight="bold">Conditional vertical diversity in the existing European 10-species SDM</text>','<text x="30" y="47" font-size="12">Fixed species allocation, H-weighted; model scenario only, not observed occupancy. Each panel ≥5 complete taxa.</text>'];let color=t=>{t=Math.max(0,Math.min(1,t));let z=[[238,244,247],[109,165,181],[24,71,104]],j=t<.5?0:1,u=t<.5?t*2:(t-.5)*2;return "rgb("+z[j].map((v,i)=>Math.round(v*(1-u)+z[j+1][i]*u)).join(",")+")"};panels.forEach(([k,label,lo,hi,nk],i)=>{let x0=25+(i%2)*535,y0=75+Math.floor(i/2)*320,x=v=>x0+15+(v+12)*9,y=v=>y0+255-(v-34)*6.15;a.push(`<text x="${x0+15}" y="${y0}" font-size="15" font-weight="bold">${label}</text><clipPath id="p${i}"><rect x="${x(-12)}" y="${y(72)}" width="468" height="${y(34)-y(72)}"/></clipPath><g clip-path="url(#p${i})">`);for(let line of coast.Europe)a.push(`<polyline points="${line.map(([u,v])=>x(u).toFixed(2)+","+y(v).toFixed(2)).join(" ")}" fill="none" stroke="#b1b6ba" stroke-width=".75"/>`);for(let r of map.filter(z=>z.n>=5&&z[nk]>=5&&Number.isFinite(z[k])))a.push(`<rect x="${(x(r.lon)-4.2).toFixed(2)}" y="${(y(r.lat)-3.4).toFixed(2)}" width="8.4" height="6.8" fill="${color((r[k]-lo)/(hi-lo))}"/>`);a.push("</g>");for(let j=0;j<100;j++)a.push(`<rect x="${x0+15+j*2.6}" y="${y0+274}" width="2.7" height="10" fill="${color(j/99)}"/>`);a.push(`<text x="${x0+15}" y="${y0+300}" font-size="11">${lo}</text><text x="${x0+270}" y="${y0+300}" font-size="11">${hi}</text>`)});a.push("</g></svg>");return a.join("\n")}
const provenance=[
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
    "path": "all_pair_layer_transfer/sdm_forest_inputs.csv",
    "blob": "b896c98dd12d178db2e20c13fd8c50f629b41c43"
  },
  {
    "path": "all_pair_layer_transfer/pair_rank/vegetation/sites.csv",
    "blob": "d902450a2400135b86a0cfcc205a988a2d09b7b5"
  },
  {
    "path": "height_sdm/v2_pr104_potential_cells.csv",
    "blob": "e7f46a90e98eb4981bc4fcec2cd0a7a2d1ebe5eb"
  },
  {
    "path": "all_pair_layer_transfer/node_ages.npz",
    "blob": "f94a6f2547711512d8191e69861d331936bfc12a"
  },
  {
    "path": "height_sdm/v2_pr104_potential_replay.cjs",
    "blob": "923902c008e635c124182ab2edfc986dc75db0c5"
  },
  {
    "path": "all_pair_layer_transfer/pair_rank/vegetation/reported_traits.csv",
    "blob": "8a3a615e08a42f15df6baf319bd5393d13d801fa"
  },
  {
    "path": "height_sdm/coastline.json",
    "blob": "29ae5aa18c85cc827e28b72418ce0c1459bb8c37"
  }
];
const root=path.resolve(__dirname,'../..');const txt=provenance.map((p,i)=>i===6?fs.readFileSync(path.join(root,p.path)).toString('base64'):fs.readFileSync(path.join(root,p.path),'utf8'));
const result=analysis(txt,readTree(b64(txt[6]),unzip,npy),provenance);
fs.writeFileSync(path.join(__dirname,'summary.json'),JSON.stringify(result.summary,null,2)+'\n');
for(const [k,n] of Object.entries({observed:'observed_panels.csv',forests:'observed_forests.csv',map:'europe_scenario_cells.csv',bands:'europe_latitude_bands.csv',mapSpecies:'europe_species.csv'}))fs.writeFileSync(path.join(__dirname,n),csvout(result[k]));
fs.writeFileSync(path.join(__dirname,'europe_scenario.svg'),svgMap(result.map,JSON.parse(txt[9]))+'\n');
