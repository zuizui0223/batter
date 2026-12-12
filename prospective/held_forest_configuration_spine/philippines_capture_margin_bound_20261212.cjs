// Outcome-aware partial identification from Duco et al. 2023 tables 2–4, not reconstructed species-layer counts.
const input={
  "source": "https://doi.org/10.53562/ajcb.75868",
  "fulltext": "https://ajcb.in/journals/full_papers_dec_2023/AJCB-Vol12-No2-75868_Duco%20et%20al.pdf",
  "table2": {
    "columns": [
      "Luzon_fragment",
      "Luzon_reforestation",
      "Mindanao_fragment",
      "Mindanao_reforestation"
    ],
    "rows": [
      {
        "species": "acerodon_jubatus",
        "counts": [
          3,
          0,
          0,
          0
        ]
      },
      {
        "species": "cynopterus_brachyotis",
        "counts": [
          1827,
          267,
          542,
          3987
        ]
      },
      {
        "species": "eonycteris_robusta",
        "counts": [
          4,
          1,
          2,
          4
        ]
      },
      {
        "species": "eonycteris_spelaea",
        "counts": [
          104,
          20,
          102,
          214
        ]
      },
      {
        "species": "macroglossus_minimus",
        "counts": [
          28,
          1,
          39,
          446
        ]
      },
      {
        "species": "pteropus_hypomelanus",
        "counts": [
          96,
          0,
          0,
          0
        ]
      },
      {
        "species": "ptenochirus_jagori",
        "counts": [
          158,
          86,
          481,
          1537
        ]
      },
      {
        "species": "ptenochirus_minor",
        "counts": [
          0,
          0,
          3,
          7
        ]
      },
      {
        "species": "pteropus_vampyrus",
        "counts": [
          5,
          0,
          1,
          1
        ]
      },
      {
        "species": "rousettus_amplexicaudatus",
        "counts": [
          349,
          231,
          1789,
          2997
        ]
      }
    ]
  },
  "table3": {
    "totals": [
      2574,
      606,
      2959,
      9193
    ],
    "effort": [
      1499284.8,
      327974.4,
      558230.4,
      1827259.2
    ]
  },
  "table4": {
    "fragment": {
      "lower": 1736,
      "upper": 3797,
      "effort_lower": 1690228.8,
      "effort_upper": 367286.4,
      "richness_lower": 7,
      "richness_upper": 10
    },
    "reforestation": {
      "lower": 5612,
      "upper": 4187,
      "effort_lower": 1560499.2,
      "effort_upper": 396864,
      "richness_lower": 7,
      "richness_upper": 8
    }
  }
};
const run=function run(d){
 const sum=a=>a.reduce((s,x)=>s+x,0),assert=(a,m)=>{if(!a)throw Error(m)};
 let t3=d.table2.rows[0].counts.map((_,i)=>sum(d.table2.rows.map(r=>r.counts[i])));assert(t3.every((n,i)=>n===d.table3.totals[i]),"table2/3 counts");
 let a=d.table2.rows.map(r=>r.counts[0]+r.counts[2]),b=d.table2.rows.map(r=>r.counts[1]+r.counts[3]),A=sum(a),B=sum(b),F=d.table4.fragment,P=d.table4.reforestation;
 assert(A===F.lower+F.upper&&B===P.lower+P.upper&&A+B===15332,"table4 counts");
 let effort_discrepancy=[d.table3.effort[0]+d.table3.effort[2]-F.effort_lower-F.effort_upper,d.table3.effort[1]+d.table3.effort[3]-P.effort_lower-P.effort_upper];
 assert(Math.abs(F.effort_lower+F.effort_upper+P.effort_lower+P.effort_upper-4014878.4)<1e-7,"table4 effort vs abstract");
 let w=a.map(x=>x/A),v=b.map(x=>x/B),p=F.upper/A,q=P.upper/B,eF=F.effort_upper/F.effort_lower,eP=P.effort_upper/P.effort_lower,TV=sum(w.map((x,i)=>Math.abs(x-v[i])))/2,overlap=sum(w.map((x,i)=>Math.min(x,v[i]))),diff=p-q,L=diff-TV;
 assert(Math.abs(TV+overlap-1)<1e-12&&eF<eP,"overlap/effort ordering");
 // Identity: diff <= TV + sum min(w,v)*(p_Fs-p_Ps), for any feasible observed joint table.
 // Primary bound is on RAW recorded fractions, no effort assumption. 
 // Under pooled fixed standardized q, e_F<e_P implies p_Fs<=p_Ps; this interpretation is conditional on Table 4 effort.
 // Stronger relaxed maximum of fragment p with p_P marginal fixed and p_Fs<=p_Ps.
 let budget=q,maxF=0,allocation=Array(w.length).fill(0);
 let ids=w.map((_,i)=>i).sort((i,j)=>(v[j]===0?Infinity:w[j]/v[j])-(v[i]===0?Infinity:w[i]/v[i])||i-j);
 for(let i of ids){let z=v[i]===0?1:Math.max(0,Math.min(1,budget/v[i]));allocation[i]=z;maxF+=w[i]*z;budget-=v[i]*z}
 assert(Math.abs(sum(v.map((x,i)=>x*allocation[i]))-q)<1e-10,"knapsack margin");
 assert(maxF<=q+TV+1e-10,"bound order");
 return {total:A+B,fragment:{n:A,p_upper:p,effort_ratio:eF,rate_ratio:(F.upper/F.effort_upper)/(F.lower/F.effort_lower)},reforestation:{n:B,p_upper:q,effort_ratio:eP,rate_ratio:(P.upper/P.effort_upper)/(P.lower/P.effort_lower)},table3_minus_table4_effort:effort_discrepancy,capture_composition_TV:TV,overlap_mass:overlap,upper_fraction_difference:diff,residual_lower_bound:L,overlap_weighted_signed_difference_lower_bound:L/overlap,minimum_residual_fraction_of_observed_difference:L/diff,relaxed_fixed_recorded_or_monotone_preference_upper_bound_fragment:maxF,excess_over_relaxed_bound:p-maxF,relaxed_optimizer_NOT_observed:allocation,provenance_note:"Published margins only; no observed species-by-layer cells. Table3/4 effort conflict retained. Primary raw bound uses counts alone. Pooled effort, site weighting, capture dependence and finite counts not calibrated. Deterministic compatibility bound, not test of true flight-height invariance."}
};
console.log(JSON.stringify({input,result:run(input)},null,2));
