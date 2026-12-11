// Standalone Node CLI; sources are printed summary values, not raw data.
const input={
  "rainho": {
    "doi": "10.1111/j.1365-2664.2010.01820.x",
    "male_bats": 8,
    "cutoff": 30,
    "target_3h": 12,
    "minutes": 180,
    "sparse": {
      "cover": [
        14,
        22
      ],
      "p": 1,
      "t": 3
    },
    "medium": {
      "cover": [
        55,
        64
      ],
      "p": 1,
      "t": 8
    },
    "dense": {
      "cover": [
        93,
        100
      ],
      "p": 0.4,
      "t": 24
    },
    "note": "p=1 is explicit optimistic reference to qualitative close-to-100%; dense p and successful times approximate printed summaries, not original trials",
    "sensitivity": {
      "p_s": [
        0.9,
        0.95,
        1
      ],
      "p_m": [
        0.9,
        0.95,
        1
      ],
      "p_d": [
        0.35,
        0.4,
        0.45
      ],
      "t_s": [
        2,
        3,
        4
      ],
      "t_m": [
        7,
        8,
        9
      ],
      "t_d": [
        23,
        24,
        25
      ]
    },
    "S": [
      0,
      5,
      15,
      30,
      60,
      66,
      90,
      120
    ],
    "R": [
      1,
      2,
      4,
      8,
      16,
      32,
      64,
      null
    ]
  },
  "frick": {
    "doi": "10.1002/2688-8319.12217",
    "data_doi": "10.7291/D1HM40",
    "fall": {
      "buzz": [
        3,
        1.5,
        5.8
      ],
      "prey": [
        16.7,
        6.4,
        43.2
      ],
      "echo": null
    },
    "spring": {
      "buzz": [
        8.5,
        4.5,
        16
      ],
      "prey": [
        26.1,
        9.2,
        72.9
      ],
      "echo": [
        4.4,
        3,
        6.5
      ]
    },
    "note": "Separate published model ratios; marginal interval rectangle not joint CI. No raw data."
  }
};
function run(I){
 const checks={n:0,max_scaled:0};function ck(a,b,m){let e=Math.abs(a-b)/Math.max(1,Math.abs(a),Math.abs(b));checks.n++;checks.max_scaled=Math.max(checks.max_scaled,e);if(e>1e-10)throw Error(m+" "+e)}
 const x=I.rainho,C=x.cutoff,stats=(p,t)=>{const d=p*t+(1-p)*C,v=p/d;ck(d,t+(1-p)*(C-t),"duration");ck(v,1/(t+(1-p)*C/p),"throughput");return {p,t,d,v,three_hour_equivalent:x.minutes*v,minimum_cycle_minutes:1/v}};
 const z=Object.fromEntries(["sparse","medium","dense"].map(k=>[k,stats(x[k].p,x[k].t)]));
 function critical(s,d){return s.p*d.d/d.p-s.d}function parity(s,d,S){let a=d.p/s.p*(s.d+S)-d.d;if(a<=1e-10)return null;let R=S/a;ck(d.p/(d.d+S/R),s.p/(s.d+S),"parity");if(R<1-1e-10)throw Error("unexpected R<1");return R}
 function rates(s,d,S,R){const delay=R===null?0:S/R,a=s.p/(s.d+delay),b=d.p/(d.d+delay),base=s.p/(s.d+S),q=b/(a+b);ck(q,1/(1+a/b),"q");return {R,sparse:a,dense:b,ratio_dense_enriched_to_sparse_base:b/base,q_dense_same_enrichment:q}}
 const primary={conditions:z,comparison:{success_only_sparse_dense:z.sparse.p/z.dense.p,successful_trial_time_dense_sparse:z.dense.t/z.sparse.t,throughput_sparse_dense:z.sparse.v/z.dense.v,throughput_medium_dense:z.medium.v/z.dense.v,dense_fraction_of_12:z.dense.three_hour_equivalent/x.target_3h,dense_minutes_per_12_at_ceiling:12/z.dense.v},critical_search_sparse:critical(z.sparse,z.dense),critical_search_medium:critical(z.medium,z.dense),scenarios:x.S.map(S=>({S,R_min_dense_vs_sparse:parity(z.sparse,z.dense,S),R_min_dense_vs_medium:parity(z.medium,z.dense,S),rates:x.R.map(R=>rates(z.sparse,z.dense,S,R))}))};
 const g=x.sensitivity,all=[];for(let ps of g.p_s)for(let ts of g.t_s)for(let pm of g.p_m)for(let tm of g.t_m)for(let pd of g.p_d)for(let td of g.t_d){let s=stats(ps,ts),m=stats(pm,tm),d=stats(pd,td);all.push({s,m,d,critical_s:critical(s,d),critical_m:critical(m,d),throughput_ratio_s:s.v/d.v,throughput_ratio_m:m.v/d.v,parity:x.S.map(S=>parity(s,d,S))})}
 const range=a=>[Math.min(...a),Math.max(...a)];let sensitivity={scenarios:all.length,dense_3h:range(all.map(v=>v.d.three_hour_equivalent)),sparse_3h:range(all.map(v=>v.s.three_hour_equivalent)),medium_3h:range(all.map(v=>v.m.three_hour_equivalent)),critical_sparse:range(all.map(v=>v.critical_s)),critical_medium:range(all.map(v=>v.critical_m)),throughput_ratio_s:range(all.map(v=>v.throughput_ratio_s)),throughput_ratio_m:range(all.map(v=>v.throughput_ratio_m)),parity_by_S:x.S.map((S,i)=>{let a=all.map(v=>v.parity[i]),b=a.filter(v=>v!==null);return {S,finite:b.length,total:a.length,finite_range:b.length?range(b):null}})};
 function quotient(a,b){return {point:a[0]/b[0],rectangle:[a[1]/b[2],a[2]/b[1]]}}function logratio(a,b){if(a[1]<=1||b[1]<=1)throw Error("domain");return {point:Math.log(a[0])/Math.log(b[0]),rectangle:[Math.log(a[1])/Math.log(b[2]),Math.log(a[2])/Math.log(b[1])]}}
 const frick={};for(let season of ["fall","spring"]){let v=I.frick[season];let a=quotient(v.buzz,v.prey),b=logratio(v.buzz,v.prey);ck(v.prey[0]**b.point,v.buzz[0],"log ratio");ck(a.point*v.prey[0],v.buzz[0],"RR ratio");frick[season]={buzz_to_prey:a,log_response_ratio:b,buzz_to_echo:v.echo?quotient(v.buzz,v.echo):null,rectangular_subproportional:a.rectangle[1]<1}}
 return {checks,primary,sensitivity,frick};
}
console.log(JSON.stringify({input,...run(input)},null,2));
