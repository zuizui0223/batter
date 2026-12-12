// Published margin arithmetic, not an individual-level fit.
const input={
  "doi": "10.3389/fphys.2013.00342",
  "source": "https://www.frontiersin.org/journals/physiology/articles/10.3389/fphys.2013.00342/full",
  "cells": [
    {
      "position": "surface",
      "distance_cm": 20,
      "reported_percent": 100,
      "n": 28
    },
    {
      "position": "surface",
      "distance_cm": 10,
      "reported_percent": 97,
      "n": 29
    },
    {
      "position": "surface",
      "distance_cm": 0,
      "reported_percent": 23,
      "n": 31
    },
    {
      "position": "air_20cm",
      "distance_cm": 20,
      "reported_percent": 100,
      "n": 25
    },
    {
      "position": "air_20cm",
      "distance_cm": 0,
      "reported_percent": 100,
      "n": 24
    },
    {
      "position": "air_20cm",
      "distance_cm": -20,
      "reported_percent": 93,
      "n": 28
    }
  ],
  "notes": "Published repeated-trial rounded percentages and denominators. Negative distance denotes above the vegetation mat; not matched to a surface treatment. Individual-level counts unavailable."
};
const run=function run(input){
 let checks=0;const assert=(x,m)=>{checks++;if(!x)throw Error(m)};
 const rows=input.cells.map(r=>{let compatible=Array.from({length:r.n+1},(_,i)=>i).filter(i=>Math.round(i/r.n*100)===r.reported_percent);assert(compatible.length===1,"unique count at printed precision");return {...r,inferred_successes:compatible[0],fraction:compatible[0]/r.n}});
 const get=(pos,d)=>rows.find(x=>x.position===pos&&x.distance_cm===d).fraction;
 let wf=get("surface",20),we=get("surface",0),af=get("air_20cm",20),ae=get("air_20cm",0);
 assert(wf===1&&af===1&&ae===1&&we>0&&we<1,"analytic bound conditions");
 let e=(3-Math.sqrt(5+4*we))/2,witness=[[1-e,we+e],[1,1-e]],obs=[[wf,we],[af,ae]];
 assert(Math.abs(witness[0][0]*witness[1][1]-witness[0][1]*witness[1][0])<1e-12,"separability witness");
 assert(witness.flat().every(x=>x>=0&&x<=1),"probability bounds");
 assert(Math.abs(Math.max(...witness.flatMap((r,i)=>r.map((x,j)=>Math.abs(x-obs[i][j]))))-e)<1e-12,"max error");
 // At error smaller than e, minimum diagonal product > maximum off-diagonal product.
 const t=e-1e-6;assert((1-t)**2>(we+t),"lower error incompatible");
 const thresholdFar=af/wf,thresholdEdge=ae/we;
 const scenarios=[1,2,3,4,thresholdEdge,5].map(surface_air_offering_ratio=>({surface_air_offering_ratio,far_air_share:af/(af+surface_air_offering_ratio*wf),edge_air_share:ae/(ae+surface_air_offering_ratio*we)}));
 return {checks,rows,matched_cells_total:28+31+25+24,all_six_trials:rows.reduce((a,b)=>a+b.n,0),risk_difference_interaction:(ae-af)-(we-wf),multiplicative_interaction:(ae/af)/(we/wf),threshold_surface_to_air_offering_ratio:{far:thresholdFar,edge:thresholdEdge},equal_offering_success_share_air:{far:af/(af+wf),edge:ae/(ae+we)},equal_offering_total_success_per_two_offerings:{far:af+wf,edge:ae+we,ratio:(ae+we)/(af+wf)},scenarios,separable_probability_minimax_absolute_error:e,separable_witness_NOT_observed:witness,limits:"Exact arithmetic on reported aggregate outcomes, inferred integer counts under whole-percent rounding, no independent bat-level inference, no choice or field calibration."}
};
console.log(JSON.stringify({input,result:run(input)},null,2));
