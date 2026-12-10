const {execFileSync}=require('child_process'),crypto=require('crypto');
const sources=[{"ref":"655eb19a93febb8cdaff038fe7084960fa4a205d","path":"manuscripts/forest_structure_resources/SAN_RAFAEL_TABLE4_20261210.json","blob":"89e907a2940102af2572fc9734a22e2f5216a26a"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_INPUT_20261205.json","blob":"5de1ad8d9c84116a60469168f30d7e85d203c71d"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json","blob":"b55265000636c27c0385b86e3c3805ff57fc660c"},{"ref":"8869f08aeb3678d6d4211374e05fa79b73d92bd1","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","blob":"e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"}];
const run=function run(src){
const A=JSON.parse(src[0]),J=JSON.parse(src[1]),T=JSON.parse(src[2]),B=1999,assert=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce((s,x)=>s+x,0),avg=a=>a.length?sum(a)/a.length:null,uniq=a=>[...new Set(a)],modes=["raw","pseudo"],splits=[[0,1,2,3],[0,1,1,1],[0,0,1,1],[0,0,0,1]],labels=["four","A_BCD","AB_CD","ABC_D"],domains=["digit","pf"];
const traits=new Map(J.traits.map(r=>[r.species,[T.full.scaled[r.species][3],T.full.scaled[r.species][4],T.full.scaled[r.species][1]]]));
let audit={source_checks:0,margin_tables:0,margin_checks:0,margin_max:0,rao_checks:0,rao_max:0,pooling_checks:0,pooling_min:1,product_checks:0,product_max:0};
let rows=A.rows.map(r=>({literal:r[0],species:r[0].toLowerCase().replaceAll(" ","_"),counts:r.slice(1),n:sum(r.slice(1))}));
assert(rows.length===29&&uniq(rows.map(r=>r.species)).length===29&&traits.size===29,"census");
for(let k=0;k<4;k++){assert(sum(rows.map(r=>r.counts[k]))===A.printed_totals[k]&&rows.filter(r=>r.counts[k]>0).length===A.printed_richness[k],"source margin");audit.source_checks+=2;}
assert(sum(rows.map(r=>r.n))===448&&rows.every(r=>r.counts.every(x=>Number.isInteger(x)&&x>=0)),"grand");
audit.source_checks+=2;
assert(!src[3].split("\n").some(l=>/san.?rafael/i.test(l.split(",")[0])),"main inventory overlap");
audit.source_checks++;
function seed(s){let x=2166136261;for(let c of s)x=Math.imul(x^c.charCodeAt(0),16777619);return(x>>>0)||1}
function rng(s){return()=>{s^=s<<13;s^=s>>>17;s^=s<<5;return(s>>>0)/4294967296}}
function metric(Q,X,groups,check){
let n=Q.length,nk=1+Math.max(...groups),Qp=Q.map(q=>Array.from({length:nk},(_,k)=>sum(q.filter((_,j)=>groups[j]===k)))),m=Array.from({length:nk},(_,k)=>avg(Qp.map(q=>q[k])));
assert(m.every(x=>x>0),"occupied layers");
let res={layer_mass:m};
for(let [d,cols] of [["digit",[0,1]],["pf",[2]]]){
let Z=X.map(x=>cols.map(k=>x[k]-avg(X.map(v=>v[k])))),V=avg(Z.map(x=>sum(x.map(v=>v*v))));
assert(V>1e-12,"nonconstant domain");
let c=Array.from({length:nk},(_,k)=>cols.map((_,j)=>avg(Qp.map((q,i)=>q[k]*Z[i][j]))));
let F=sum(c.map((v,k)=>sum(v.map(x=>x*x))/m[k]))/V;
assert(F>=-1e-10&&F<=1+1e-10,"range");
let R=null,G=null;
if(nk===2){let s=avg(Qp.map(q=>(q[1]-m[1])**2));R=s/(m[1]*(1-m[1]));G=s>1e-20?sum(c[1].map(x=>x*x))/(s*V):0;let e=Math.abs(F-R*G);audit.product_checks++;audit.product_max=Math.max(audit.product_max,e);assert(e<1e-10,"product");}
if(check){let pooled=0,within=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++){let dist=sum(Z[i].map((v,k)=>(v-Z[j][k])**2));pooled+=dist/n**2;within+=dist/n**2*sum(m.map((v,k)=>Qp[i][k]*Qp[j][k]/v));}let e=Math.abs(F-(1-within/pooled));audit.rao_checks++;audit.rao_max=Math.max(audit.rao_max,e);assert(e<1e-10,"Rao");}
res[d]={F,R,G};
}return res;
}
function calc(C,X,mode,check=false){let a=mode==="raw"?0:.5,Q=C.map(r=>r.map(x=>(x+a)/(sum(r)+4*a))),parts=Object.fromEntries(splits.map((g,i)=>[labels[i],metric(Q,X,g,check)]));for(let k of labels.slice(1))for(let d of domains){let e=parts.four[d].F-parts[k][d].F;audit.pooling_checks++;audit.pooling_min=Math.min(audit.pooling_min,e);assert(e>=-1e-10,"pooling inequality");}
let stats={};for(let k of labels){for(let d of domains)stats[k+"_"+d]=parts[k][d].F;stats[k+"_contrast"]=parts[k].digit.F-parts[k].pf.F;}
return{parts,stats,positions:Q.map(q=>{let m=sum(q.map((v,i)=>v*i/3));return {mean:m,sd:Math.sqrt(sum(q.map((v,i)=>v*(i/3-m)**2)))}})};
}
function quant(a,p){let b=a.slice().sort((x,y)=>x-y),v=(b.length-1)*p,i=Math.floor(v);return b[i]+(v-i)*(b[Math.min(i+1,b.length-1)]-b[i]);}
let results={},cache=new Map;
for(let cut of [5,10]){let eligible=rows.filter(r=>traits.has(r.species)&&r.n>=cut).sort((a,b)=>a.species.localeCompare(b.species)),C=eligible.map(r=>r.counts),N=eligible.map(r=>r.n),M=[0,1,2,3].map(k=>sum(C.map(r=>r[k]))),census={cut,n:eligible.length,records:sum(N),totals:M,rows:eligible,eligible:eligible.length>=5&&M.every(x=>x>0)};
if(!census.eligible){results[cut]={census,stop:"support"};continue;}
let k=eligible.map(r=>r.species).join("|");
if(cache.has(k)){results[cut]={census,reused_from:cache.get(k).cut,modes:cache.get(k).modes};continue;}
let X=eligible.map(r=>traits.get(r.species)),out={},rand=rng(seed("San_Rafael|"+k)),base=M.flatMap((v,j)=>Array.from({length:v},()=>j));for(let mode of modes){let obs=calc(C,X,mode,true);out[mode]={observed:obs,reference_draws:Object.fromEntries(Object.keys(obs.stats).map(k=>[k,[]]))};}
for(let b=0;b<B;b++){let a=base.slice();for(let i=a.length-1;i>0;i--){let j=Math.floor(rand()*(i+1));[a[i],a[j]]=[a[j],a[i]];}let pos=0,table=N.map(n=>{let x=[0,0,0,0];for(let i=0;i<n;i++)x[a[pos++]]++;return x;});let e=Math.max(...N.map((v,i)=>Math.abs(v-sum(table[i]))),...M.map((v,j)=>Math.abs(v-sum(table.map(r=>r[j])))));audit.margin_tables++;audit.margin_checks+=N.length+4;audit.margin_max=Math.max(audit.margin_max,e);assert(e===0,"fixed margin");
for(let mode of modes){let x=calc(table,X,mode).stats;for(let k of Object.keys(x))out[mode].reference_draws[k].push(x[k]);}}
for(let mode of modes){let o=out[mode],obs=o.observed.stats;o.reference=Object.fromEntries(Object.entries(o.reference_draws).map(([k,a])=>[k,{mean:avg(a),lo:quant(a,.025),hi:quant(a,.975),upper_tail:(1+a.filter(v=>v>=obs[k]-1e-12).length)/(B+1),excess:obs[k]-avg(a)}]));delete o.reference_draws;o.retained=Object.fromEntries(labels.slice(1).map(k=>[k,Object.fromEntries(domains.map(d=>[d,o.observed.parts.four[d].F>1e-15?o.observed.parts[k][d].F/o.observed.parts.four[d].F:null]))]));}
results[cut]={census,modes:out};cache.set(k,{cut,modes:out});
}
return{audit,source_summary:{rows:rows.length,records:448,layer_totals:A.printed_totals,richness:A.printed_richness,exact_complete_taxa_any_count:rows.filter(r=>traits.has(r.species)).map(r=>({species:r.species,n:r.n}))},draws:B,results,limits:"Single pooled understory campaign, nominal equal stacked nets, no true height/detection calibration, no independent G3 comparison; conditional within-panel record-exchangeability reference."};
};
const src=sources.map(s=>{const b=execFileSync('git',['show',s.ref+':'+s.path],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s.blob)throw Error('pin');return b.toString('utf8')});console.log(JSON.stringify({...run(src),sources},null,2));
