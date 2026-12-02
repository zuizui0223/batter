// V59 offline replay: node macro_fd_v59_conditional_dispersion_stress.mjs records.csv amana_forest.csv V58_RESULT.json output.json
import fs from 'node:fs';
import crypto from 'node:crypto';
const raws=process.argv.slice(2,5).map(x=>fs.readFileSync(x));
for(let i=0;i<3;i++){const b=raws[i],h=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(h!==['8c8aa538c031709a78e00c2018c11d683bb769c8','8b96c4977b3f73ef675ab82d22ff604a20142920','694190401cfe4935f8a7931c06398c11ebd275ba'][i])throw Error('blob mismatch')}
function analyze(raw,extended,prior){
const need=(x,m)=>{if(!x)throw Error(m)},avg=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null,uniq=a=>[...new Set(a)],group=(a,key)=>{let m=new Map();for(let x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
const parse=(raw,header)=>{let lines=raw.trim().split(/\r?\n/);need(lines.shift()===header,"schema");return lines.map(l=>l.split(","))};
const key=a=>[a.continent,a.method,a.unit,a.landscape,a.study,a.context].join("|");
const label=a=>[a.continent,a.method,a.unit].join("|");
const rows=parse(raw,"continent,method,landscape,study,context,species,lower,upper,unit,above_canopy").map(a=>{need(a.length===10,"row length");let [continent,method,landscape,study,context,species,lo,hi,unit,above]=a;let lower=Number(lo),upper=Number(hi);need(lo!==""&&hi!==""&&Number.isFinite(lower)&&Number.isFinite(upper)&&lower>=0&&upper>=0&&["False","True"].includes(above),"counts");return {continent,method,landscape,study,context,species,lower,upper,unit,above:above==="True"}});
need(rows.length===191&&uniq(rows.map(x=>x.species)).length===94&&uniq(rows.map(key)).length===16,"old roster");
function norm(x){return x.toLowerCase().trim().replace(/\s+/g,"_").replace(/^myotis_daubentoni$/,"myotis_daubentonii").replace(/^lasiurus_blossevilli$/,"lasiurus_blossevillii")}
const old=rows.filter(x=>x.study==="Marques"&&x.landscape==="Amana");need(old.length===5,"old Amana");
const newer=parse(extended,"species,ground,subcanopy,canopy").map(a=>{need(a.length===4&&a.slice(1).every(v=>v!==""&&Number.isInteger(Number(v))&&Number(v)>=0),"expanded schema");return {...old[0],species:norm(a[0]),lower:Number(a[1]),upper:Number(a[3])}});
need(newer.length===22&&uniq(newer.map(x=>x.species)).length===22,"expanded roster");
for(let x of old){let z=newer.find(a=>a.species===norm(x.species));need(z&&z.lower===x.lower&&z.upper===x.upper,"original five counts replay")}
const expanded=[...rows.filter(x=>!(x.study==="Marques"&&x.landscape==="Amana")).map(x=>({...x,species:norm(x.species)})),...newer];need(expanded.length===208,"expanded rows");
const maxN=Math.max(...rows.concat(expanded).map(x=>x.lower+x.upper));let lf=[0];for(let i=1;i<=Math.ceil(maxN);i++)lf.push(lf[i-1]+Math.log(i));
const logchoose=(n,k)=>lf[n]-lf[k]-lf[n-k],ladd=(a,b)=>a===-Infinity?b:b===-Infinity?a:Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
function dp(n1,n2,u,target,temp){
 let lo=n1.map((n,i)=>Math.max(0,u[i]-n2[i])),hi=n1.map((n,i)=>Math.min(n,u[i])),width=hi.map((v,i)=>v-lo[i]),T=target-lo.reduce((s,x)=>s+x,0);
 need(T>=0&&T<=width.reduce((s,x)=>s+x,0),"conditional target feasible");
 const lw=width.map((n,i)=>Array.from({length:n+1},(_,j)=>(logchoose(n1[i],lo[i]+j)+logchoose(n2[i],u[i]-lo[i]-j))/temp));
 let ns=n1.length,S=Array(ns+1);S[ns]=Float64Array.of(0);let states=1,trans=0;
 for(let i=ns-1;i>=0;i--){
   const m=Math.min(T,width[i]+S[i+1].length-1);states+=m+1;if(states>2000000)return null;
   const s=new Float64Array(m+1).fill(-Infinity);
   for(let j=0;j<=Math.min(width[i],m);j++){let lim=Math.min(S[i+1].length-1,m-j);trans+=lim+1;if(trans>20000000)return null;for(let k=0;k<=lim;k++)s[j+k]=ladd(s[j+k],lw[i][j]+S[i+1][k])}
   S[i]=s;
 }
 need(Number.isFinite(S[0][T]),"DP normalization");let maxerr=0;
 let cache=Array.from({length:ns},()=>new Map());
 function probs(i,t){if(cache[i].has(t))return cache[i].get(t);let start=Math.max(0,t-(S[i+1].length-1)),end=Math.min(width[i],t),p=[];for(let j=start;j<=end;j++)p.push(Math.exp(lw[i][j]+S[i+1][t-j]-S[i][t]));let s=p.reduce((s,x)=>s+x,0);maxerr=Math.max(maxerr,Math.abs(s-1));need(Math.abs(s-1)<1e-8,"conditional probabilities");let v={start,p,sum:s};cache[i].set(t,v);return v}
 function draw(rng){let t=T,x=[];for(let i=0;i<ns;i++){let {start,p,sum}=probs(i,t);let r=rng()*sum,k=0;while(k<p.length-1&&r>=p[k]){r-=p[k];k++}let j=start+k;t-=j;x.push(j+lo[i])}need(t===0&&x.reduce((a,b)=>a+b,0)===target&&x.every((v,i)=>v>=lo[i]&&v<=hi[i]),"draw margins");return x}
 return {draw,probs,T,states,trans,normalization_error:()=>maxerr};
}
const toys={};
for(const T of [1,2,Infinity]){const toy=dp([2,2],[2,2],[2,2],2,T),p=toy.probs(0,2).p,w=[1,16,1].map(x=>Math.pow(x,1/T)),s=w.reduce((a,b)=>a+b,0);need(p.every((x,i)=>Math.abs(x-w[i]/s)<1e-12),"toy exact");toys[String(T)]=p;}
function rng(seed){let x=seed>>>0;return ()=>{x=(x+0x6D2B79F5)>>>0;let t=Math.imul(x^(x>>>15),1|x);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296}}
let maxIdentity=0,maxMarginError=0,maxReplayError=0;
function metric(x,z,n,m,c){
 let y=x.map((v,i)=>Math.log((v+c)/(n[i]-v+c))),w=z.map((v,i)=>Math.log((v+c)/(m[i]-v+c)));
 let a=0,b=0,cross=0,msd=0,nn=0,sign=0,nz=0;
 for(let i=0;i<y.length;i++)for(let j=i+1;j<y.length;j++){let d=y[i]-y[j],e=w[i]-w[j];a+=d*d;b+=e*e;cross+=d*e;msd+=(d-e)**2;nn++;if(d!==0&&e!==0){nz++;sign+=Math.sign(d)===Math.sign(e)}}
 a/=nn;b/=nn;cross/=nn;msd/=nn;let r=Math.sqrt(a),s=Math.sqrt(b),amp=(r-s)**2,shape=Math.max(0,2*(r*s-cross));maxIdentity=Math.max(maxIdentity,Math.abs(msd-amp-shape));need(Math.abs(msd-amp-shape)<1e-10,"decomposition");
 return {msd,amplitude:amp,shape,cosine:r*s>1e-15?cross/(r*s):null,sign_concordance:nz?sign/nz:null,rms1:r,rms2:s,amplitude_ratio:s>1e-15?r/s:null};
}
const qtile=(a,q)=>{let s=a.slice().sort((x,y)=>x-y),i=(s.length-1)*q,l=Math.floor(i);return s[l]+(s[Math.ceil(i)]-s[l])*(i-l)};
const fields=["msd","amplitude","shape","cosine","sign_concordance"];
function run(source,min,c,temp){
 need(uniq(source.map(x=>key(x)+"|"+x.species)).length===source.length,"duplicate row");
 const elig=source.filter(x=>!x.above&&x.unit!=="calls_per_night"&&x.lower+x.upper>=min);need(elig.every(x=>Number.isInteger(x.lower)&&Number.isInteger(x.upper)),"integer");
 const contexts=[...group(elig,key).entries()].sort((a,b)=>a[0].localeCompare(b[0])).map(([id,v])=>({id,base:v[0],species:new Map(v.map(x=>[x.species,x]))}));
 const pairRows=[];let supported=0;
 for(let i=0;i<contexts.length;i++)for(let j=i+1;j<contexts.length;j++){
  const a=contexts[i],b=contexts[j];if(a.base.landscape===b.base.landscape||label(a.base)!==label(b.base))continue;
  const sp=[...a.species.keys()].filter(s=>b.species.has(s)).sort();if(sp.length<3)continue;
  const x=sp.map(s=>a.species.get(s).upper),z=sp.map(s=>b.species.get(s).upper),n=sp.map(s=>a.species.get(s).upper+a.species.get(s).lower),m=sp.map(s=>b.species.get(s).upper+b.species.get(s).lower),u=x.map((v,k)=>v+z[k]),t=x.reduce((s,v)=>s+v,0);
  let obs=metric(x,z,n,m,c),D=dp(n,m,u,t,temp);
  let row={a:a.id,b:b.id,group:label(a.base),landscape_pair:[a.base.landscape,b.base.landscape].sort().join("|"),landscapes:[a.base.landscape,b.base.landscape].sort(),species:sp,observed:obs,reference:null,status:D?"SCORED":"DP_CAP_STOP"};
  if(D){const rand=rng(20261202+supported);supported++;const sim=[];for(let k=0;k<1999;k++){let kx=D.draw(rand);let kz=u.map((v,j)=>v-kx[j]);need(kz.every((v,j)=>v>=0&&v<=m[j]),"second margin");sim.push(metric(kx,kz,n,m,c))}
   maxMarginError=Math.max(maxMarginError,D.normalization_error());
   row.reference=Object.fromEntries(fields.map(f=>{const vals=sim.map(x=>x[f]).filter(x=>x!==null);let ob=obs[f];return [f,vals.length?{n:vals.length,mean:avg(vals),interval:[qtile(vals,.025),qtile(vals,.975)],upper_tail:ob===null?null:(1+vals.filter(v=>v>=ob-1e-12).length)/(vals.length+1),lower_tail:ob===null?null:(1+vals.filter(v=>v<=ob+1e-12).length)/(vals.length+1)}:null]}));
   row.reference.states=D.states;row.reference.transitions=D.trans;
   row.above_reference=Object.fromEntries(["msd","amplitude","shape"].map(f=>[f,obs[f]>row.reference[f].interval[1]+1e-12]));
  }pairRows.push(row);
 }
 const scored=pairRows.filter(x=>x.status==="SCORED");
 function summary(q){const result={};for(let f of fields){result[f]={observed:avg(q.map(x=>x.observed[f]).filter(x=>x!==null)),reference:avg(q.map(x=>x.reference[f]?.mean).filter(x=>x!=null))}}for(let f of ["msd","amplitude","shape"])result[f].fraction_above=avg(q.map(x=>x.above_reference[f]?1:0));return result}
 const LP=[...group(scored,x=>x.group+"|"+x.landscape_pair).values()].map(q=>({group:q[0].group,landscape_pair:q[0].landscape_pair,landscapes:q[0].landscapes,context_pairs:q.length,metrics:summary(q)}));
 function avgMetrics(q){return Object.fromEntries(fields.map(f=>[f,Object.fromEntries(["observed","reference",...(["msd","amplitude","shape"].includes(f)?["fraction_above"]:[])].map(k=>[k,avg(q.map(x=>x.metrics[f][k]).filter(x=>x!=null))]))]))}
 const groups=[...group(LP,x=>x.group).values()].map(q=>({group:q[0].group,landscape_pairs:q.length,metrics:avgMetrics(q)}));
 const overall=groups.length?avgMetrics(groups):null;
 const distinctPairs=[...group(LP,x=>x.landscape_pair).values()].map(q=>({landscape_pair:q[0].landscape_pair,method_units:q.length,msd_above_fraction:avg(q.map(x=>x.metrics.msd.fraction_above)),shape_above_fraction:avg(q.map(x=>x.metrics.shape.fraction_above)),amplitude_above_fraction:avg(q.map(x=>x.metrics.amplitude.fraction_above))}));
 let nl=uniq(scored.flatMap(x=>x.landscapes)).length,ncont=uniq(scored.map(x=>x.group.split("|")[0])).length,ng=distinctPairs.length;
 const above=distinctPairs.filter(x=>x.msd_above_fraction>=.5).length;
 return {source_rows:source.length,source_species:uniq(source.map(x=>x.species)).length,min,c,context_pairs:pairRows.length,scored_context_pairs:scored.length,unique_landscapes:nl,continents:ncont,distinct_landscape_pairs:ng,unique_species:uniq(scored.flatMap(x=>x.species)).length,landscape_pairs_above_reference:above,descriptive_gate:nl>=5&&ncont>=2&&ng>0&&above>=Math.ceil(ng/2),overall,shape_share:overall&&overall.msd.observed>0?overall.shape.observed/overall.msd.observed:null,groups,landscape_pair_summaries:LP,distinct_landscape_pair_summary:distinctPairs,pairs:pairRows};
}
function compare(x,y,path){if(typeof x==="number"){need(typeof y==="number","replay numeric "+path);const e=Math.abs(x-y);maxReplayError=Math.max(maxReplayError,e);need(e<1e-10,"replay numeric "+path+" "+e)}else if(x===null||typeof x!=="object"){need(x===y,"replay value "+path)}else{need(y&&typeof y==="object"&&Object.keys(x).length===Object.keys(y).length,"replay keys "+path);for(let k of Object.keys(x))compare(x[k],y[k],path+"."+k)}}
const out={};
for(const [name,source] of [["primary",rows],["expanded",expanded]]){
 const results={};
 for(let temp of [1,2,4,8,16,32,64,Infinity]){
   const r=run(source,5,.5,temp);need(r.context_pairs===14&&r.scored_context_pairs===14,"support drift");
   if(temp===1)compare(r,prior.analyses[name],name);
   else {const q=results["1"];for(let i=0;i<r.pairs.length;i++){const x=r.pairs[i],y=q.pairs[i];need(x.a===y.a&&x.b===y.b&&JSON.stringify(x.species)===JSON.stringify(y.species),"pair drift");compare(x.observed,y.observed,name+".observed."+i);}}
   results[String(temp)]=r;
 }
 const keys=Object.keys(results),first=keys.find(k=>!results[k].descriptive_gate)??null;
 out[name]={results,first_tested_fail:first,subsequent_pass:first===null?false:keys.slice(keys.indexOf(first)+1).some(k=>results[k].descriptive_gate)};
}
return {status:"COMPLETE",source_overlap_verified:5,reference_draws_per_pair:1999,temperature_order:["1","2","4","8","16","32","64","Infinity"],toy_exact_probabilities:toys,max_identity_error:maxIdentity,max_conditional_normalization_error:maxMarginError,max_V58_replay_error:maxReplayError,analyses:out};
}
fs.writeFileSync(process.argv[5],JSON.stringify(analyze(raws[0].toString('utf8'),raws[1].toString('utf8'),JSON.parse(raws[2].toString('utf8'))),null,2)+'\n');
