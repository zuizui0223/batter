const fs=require('fs');
function analyse(d,draws=9999){
const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length,cols=[0,1,2,3,4];
let state=20261202;function rng(){state=(state+0x6D2B79F5)|0;let t=state;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296}
const q=a=>{let b=[...a].sort((x,y)=>x-y);return [.025,.5,.975].map(p=>b[Math.floor(p*(b.length-1))])};
function collapse(key,filter){let r=d.rows.filter(filter),g=[...new Set(r.map(x=>x[key]))].sort();return {labels:g,matrix:cols.map(i=>g.map(k=>sum(r.filter(x=>x[key]===k).map(x=>x[4+i]))))}}
function distances(m){const pp=m.map(r=>{const n=sum(r);if(!(n>0))throw Error("zero stratum");return r.map(x=>x/n)});return {TV:cols.slice(1).map(i=>.5*sum(pp[i].map((p,j)=>Math.abs(p-pp[i-1][j])))),sqrtJS:cols.slice(1).map(i=>Math.sqrt(.5*sum(pp[i].map((p,j)=>{let b=pp[i-1][j],z=(p+b)/2;return (p?p*Math.log(p/z):0)+(b?b*Math.log(b/z):0)}))))}}
function metric(a){return {boundary_minus_max_internal:a[3]-Math.max(...a.slice(0,3)),boundary_minus_mean_internal:a[3]-mean(a.slice(0,3))}}
function cohort(c){const {matrix,labels}=c,tot=matrix.map(sum),min=Math.min(...tot),obs=distances(matrix),pool=matrix.map(r=>r.flatMap((n,i)=>Array(n).fill(i)));
const sim={TV:{boundary_minus_max_internal:[],boundary_minus_mean_internal:[]},sqrtJS:{boundary_minus_max_internal:[],boundary_minus_mean_internal:[]}};
let fraction=0;
for(let k=0;k<draws;k++){const m=pool.map(p=>{let a=p.slice(),out=Array(labels.length).fill(0);for(let j=0;j<min;j++){let t=j+Math.floor(rng()*(a.length-j));[a[j],a[t]]=[a[t],a[j]];out[a[j]]++}if(sum(out)!==min)throw Error("rarefaction margin");return out});let dist=distances(m);for(const [key,arr] of Object.entries(dist)){let r=metric(arr);for(const [k,v] of Object.entries(r))sim[key][k].push(v)}fraction+=dist.TV[3]>=Math.max(...dist.TV.slice(0,3))}
return {labels,totals:tot,equal_count:min,composition:matrix.map(r=>r.map(v=>v/sum(r))),observed:obs,contrasts:Object.fromEntries(Object.entries(obs).map(([k,v])=>[k,metric(v)])),equal_count_intervals:Object.fromEntries(Object.entries(sim).map(([k,v])=>[k,Object.fromEntries(Object.entries(v).map(([n,a])=>[n,q(a)]))])),fraction_boundary_largest_TV: fraction/draws}}
const panels={taxon:collapse(1,r=>r[1]!==null),guild:collapse(2,r=>r[2]!==null),exact_all:collapse(0,r=>r[3]),exact_ge5:collapse(0,r=>r[3]&&sum(r.slice(4))>=5),exact_ge10:collapse(0,r=>r[3]&&sum(r.slice(4))>=10)};
const results=Object.fromEntries(Object.entries(panels).map(([k,v])=>[k,cohort(v)]));
const g=results.guild;const weights={closed:0,edge:1,open:2};g.open_edge_closed_mean=g.composition.map(row=>sum(row.map((p,j)=>p*weights[g.labels[j]])));
const f=d.froidevaux;const ratios=f.rows.map(([guild,a,b])=>({guild,raw_gap_interior:b/a,nominal_detector_adjusted_gap_interior:2*b/a}));
return{status:"PUBLISHED_AGGREGATE_ONLY",seed:20261202,draws,source_checks:{distinct_minute_count_total:sum(d.source.distinct_minute_counts),taxon_label_minute_total:sum(results.taxon.totals),guild_label_minute_total:sum(results.guild.totals),all_label_minute_totals:cols.map(i=>sum(d.rows.map(r=>r[4+i])))},results,muller_height_space:d.muller_z,froidevaux:{ratios,combined_estimates:f.combined_leaf_on_off},limits:["Layer profile is aggregated activity; no site-level structure/activity pairs, no biological sampling inference.","Equal-count rarefaction describes sensitivity to unequal label-entry totals, not independent uncertainty.","Taxon groups and guilds share records, not independent datasets.","Froidevaux gap vs interior pools two interior heights, no direct vertical portability inference."]};
}
console.log(JSON.stringify(analyse(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))),null,2));
