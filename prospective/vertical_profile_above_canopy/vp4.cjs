// VP4: node vp4.cjs > VP4_RESULT.json
const data=[
  {
    "taxon": "Myotis bechsteinii",
    "guild": "Closed",
    "counts": [
      13,
      5,
      16,
      19,
      3
    ],
    "spaced": true
  },
  {
    "taxon": "Myotis nattereri",
    "guild": "Closed",
    "counts": [
      1,
      2,
      1,
      2,
      0
    ],
    "spaced": false
  },
  {
    "taxon": "Barbastella barbastellus",
    "guild": "Edge",
    "counts": [
      2,
      0,
      3,
      0,
      5
    ],
    "spaced": true
  },
  {
    "taxon": "Myotis daubentoni",
    "guild": "Edge",
    "counts": [
      13,
      14,
      16,
      0,
      0
    ],
    "spaced": true
  },
  {
    "taxon": "Myotis myotis",
    "guild": "Edge",
    "counts": [
      3,
      4,
      0,
      2,
      0
    ],
    "spaced": false
  },
  {
    "taxon": "Pipistrellus pipistrellus",
    "guild": "Edge",
    "counts": [
      79,
      80,
      48,
      18,
      191
    ],
    "spaced": true
  },
  {
    "taxon": "Eptesicus nilssonii",
    "guild": "Open",
    "counts": [
      1,
      0,
      11,
      24,
      107
    ],
    "spaced": true
  },
  {
    "taxon": "Eptesicus serotinus",
    "guild": "Open",
    "counts": [
      0,
      0,
      0,
      0,
      2
    ],
    "spaced": false
  },
  {
    "taxon": "Nyctalus leisleri",
    "guild": "Open",
    "counts": [
      2,
      0,
      0,
      0,
      1
    ],
    "spaced": true
  },
  {
    "taxon": "Nyctalus noctula",
    "guild": "Open",
    "counts": [
      0,
      0,
      0,
      2,
      17
    ],
    "spaced": true
  },
  {
    "taxon": "Pipistrellus nathusii",
    "guild": "Open",
    "counts": [
      0,
      0,
      0,
      1,
      4
    ],
    "spaced": false
  },
  {
    "taxon": "Vespertilio murinus",
    "guild": "Open",
    "counts": [
      0,
      0,
      0,
      8,
      19
    ],
    "spaced": true
  }
];
function run(data){
const Z=[0,.25,.5,.75,1],sum=a=>a.reduce((s,v)=>s+v,0),mean=a=>a.length?sum(a)/a.length:null;let checks=0,maxerror=0;const ok=(v,m)=>{checks++;if(!v)throw Error(m)},near=(x,y,m)=>{let e=Math.abs(x-y);maxerror=Math.max(maxerror,e);ok(e<1e-10,m+" "+e)};
function norm(a){const s=sum(a);return s?a.map(v=>v/s):null}
function metrics(p){if(!p)return null;let m=sum(p.map((v,i)=>v*Z[i])),sd=Math.sqrt(sum(p.map((v,i)=>v*(Z[i]-m)**2))),eff=Math.exp(-sum(p.map(v=>v>0?v*Math.log(v):0)));near(sum(p),1,"mass");return {mean:m,sd,effective_bins:eff}}
function species(r){ok(r.counts.length===5&&r.counts.every(x=>Number.isInteger(x)&&x>=0),"counts");const n=sum(r.counts),w=sum(r.counts.slice(0,4)),p=norm(r.counts),q=norm([...r.counts.slice(0,4),0]),full=metrics(p),inside=metrics(q);if(inside)near(full.mean-inside.mean,p[4]*(1-inside.mean),"centroid decomposition");return {...r,n,within:w,upper_share:p[4],full,inside,full_profile:p,inside_profile:q,delta_mean:inside?full.mean-inside.mean:null,delta_sd:inside?full.sd-inside.sd:null}}
function bounds(r,K,h){let p=norm(r.counts.map(x=>x+h));let x=p[4],lo=x/(x+K*(1-x)),hi=K*x/(K*x+1-x);let corners=Array.from({length:32},(_,i)=>norm(p.map((v,j)=>v*(i&(1<<j)?K:1)))[4]);near(lo,Math.min(...corners),"lower bound");near(hi,Math.max(...corners),"upper bound");return [lo,hi]}
function group(r){if(!r.length)return null;let common=r.filter(x=>x.inside);return {n:r.length,recorded:sum(r.map(x=>x.n)),upper:sum(r.map(x=>x.counts[4])),mean_upper:mean(r.map(x=>x.upper_share)),weighted_upper:sum(r.map(x=>x.counts[4]))/sum(r.map(x=>x.n)),within_support_ge5:r.filter(x=>x.within>=5).length,complete_case_n:common.length,mean_shift:mean(common.map(x=>x.delta_mean)),mean_sd_shift:mean(common.map(x=>x.delta_sd)),sd_increase_on_restoring_upper:common.filter(x=>x.delta_sd>1e-12).length,sd_decrease_on_restoring_upper:common.filter(x=>x.delta_sd< -1e-12).length}}
function tv(a,b){return .5*sum(a.map((x,i)=>Math.abs(x-b[i])))}
const rows=data.map(species),arms=[];for(let spaced of [true,false])for(let threshold of [0,5,10,20]){let a=rows.filter(r=>(!spaced||r.spaced)&&r.n>=threshold),op=a.filter(r=>r.guild==="Open"),other=a.filter(r=>r.guild!=="Open");ok(op.length+other.length===a.length,"roster closure");let pairs=[];for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){let x=a[i],y=a[j];if(x.inside&&y.inside){let f=tv(x.full_profile,y.full_profile),q=tv(x.inside_profile,y.inside_profile);pairs.push({a:x.taxon,b:y.taxon,cross:(x.guild==="Open")!==(y.guild==="Open"),full:f,inside:q,change:f-q})}}
let cross=pairs.filter(p=>p.cross);let b=[];for(let h of [0,.5])for(let K of [1,1.5,2,3,4]){let boundsRows=a.map(r=>({taxon:r.taxon,guild:r.guild,bounds:bounds(r,K,h)})),o=boundsRows.filter(r=>r.guild==="Open"),e=boundsRows.filter(r=>r.guild!=="Open"),n=o.length*e.length;let robust=o.flatMap(x=>e.map(y=>x.bounds[0]>y.bounds[1]+1e-12)).filter(Boolean).length;b.push({K,h,open:[mean(o.map(x=>x.bounds[0])),mean(o.map(x=>x.bounds[1]))],other:[mean(e.map(x=>x.bounds[0])),mean(e.map(x=>x.bounds[1]))],difference:[mean(o.map(x=>x.bounds[0]))-mean(e.map(x=>x.bounds[1])),mean(o.map(x=>x.bounds[1]))-mean(e.map(x=>x.bounds[0]))],robust_pairs:robust,pairs:n})}
arms.push({spaced,threshold,all:group(a),open:group(op),other:group(other),pair_n:pairs.length,all_tv_full:mean(pairs.map(p=>p.full)),all_tv_inside:mean(pairs.map(p=>p.inside)),cross_pairs:cross.length,cross_tv_full:mean(cross.map(p=>p.full)),cross_tv_inside:mean(cross.map(p=>p.inside)),cross_tv_increase:cross.filter(p=>p.change>1e-12).length,cross_tv_decrease:cross.filter(p=>p.change< -1e-12).length,bounds:b})}
return {source:"Müller et al. 2013 Table 1; text extraction only, not independent visual transcription",rows,arms,checks,maxerror};
}
if(require.main===module)console.log(JSON.stringify(run(data),null,2));
module.exports={run,data};
