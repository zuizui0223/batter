// node vp5.cjs > VP5_RESULT.json
const donor=[
  {
    "species": "Myotis riparius",
    "guild": "forest",
    "lower": [
      489,
      16,
      148
    ],
    "upper": [
      2629,
      105,
      1390
    ],
    "total": 4777
  },
  {
    "species": "Pteronotus gymnonotus",
    "guild": "flexible",
    "lower": [
      164,
      5,
      72
    ],
    "upper": [
      336,
      17,
      143
    ],
    "total": 737
  },
  {
    "species": "Pteronotus alitonus",
    "guild": "flexible",
    "lower": [
      5573,
      278,
      4444
    ],
    "upper": [
      5579,
      159,
      4020
    ],
    "total": 20053
  },
  {
    "species": "Cormura brevirostris",
    "guild": "edge",
    "lower": [
      188,
      4,
      259
    ],
    "upper": [
      1781,
      50,
      3317
    ],
    "total": 5599
  },
  {
    "species": "Peropteryx kappleri",
    "guild": "edge",
    "lower": [
      82,
      1,
      22
    ],
    "upper": [
      3196,
      151,
      3717
    ],
    "total": 7169
  },
  {
    "species": "Peropteryx macrotis",
    "guild": "edge",
    "lower": [
      337,
      3,
      195
    ],
    "upper": [
      6923,
      1174,
      5238
    ],
    "total": 13870
  },
  {
    "species": "Saccopteryx bilineata",
    "guild": "edge",
    "lower": [
      604,
      4,
      2416
    ],
    "upper": [
      6089,
      836,
      30319
    ],
    "total": 40268
  },
  {
    "species": "Saccopteryx leptura",
    "guild": "edge",
    "lower": [
      271,
      0,
      651
    ],
    "upper": [
      7231,
      957,
      16344
    ],
    "total": 25454
  }
];
const target=[
  {
    "species": "Peropteryx trinitatis",
    "lower": 0,
    "upper": 1,
    "total": 1
  },
  {
    "species": "Pteronotus sp.",
    "lower": 0,
    "upper": 1,
    "total": 1
  },
  {
    "species": "Saccopteryx gymnura",
    "lower": 1,
    "upper": 0,
    "total": 1
  },
  {
    "species": "Diclidurus sp.",
    "lower": 2,
    "upper": 3,
    "total": 5
  },
  {
    "species": "Molossus molossus",
    "lower": 0,
    "upper": 20,
    "total": 20
  },
  {
    "species": "Pteronotus gymnonotus",
    "lower": 2,
    "upper": 19,
    "total": 21
  },
  {
    "species": "Pteronotus rubiginosus",
    "lower": 20,
    "upper": 15,
    "total": 35
  },
  {
    "species": "Lasiurus blossevilli/Rhogeessa io",
    "lower": 0,
    "upper": 37,
    "total": 37
  },
  {
    "species": "Lasiurus sp.",
    "lower": 69,
    "upper": 3,
    "total": 72
  },
  {
    "species": "Phyllostomidae",
    "lower": 13,
    "upper": 84,
    "total": 97
  },
  {
    "species": "Myotis riparius",
    "lower": 203,
    "upper": 2,
    "total": 205
  },
  {
    "species": "Myotis simus/nigricans",
    "lower": 143,
    "upper": 88,
    "total": 231
  },
  {
    "species": "Molossidae group B",
    "lower": 55,
    "upper": 198,
    "total": 253
  },
  {
    "species": "Molossidae group A",
    "lower": 57,
    "upper": 214,
    "total": 271
  },
  {
    "species": "Pteronotus alitonus",
    "lower": 362,
    "upper": 4,
    "total": 366
  },
  {
    "species": "Cormura brevirostris",
    "lower": 10,
    "upper": 379,
    "total": 389
  },
  {
    "species": "Saccopteryx leptura",
    "lower": 397,
    "upper": 671,
    "total": 1068
  },
  {
    "species": "Peropteryx kappleri",
    "lower": 280,
    "upper": 1264,
    "total": 1544
  },
  {
    "species": "Centronycteris maximiliani",
    "lower": 1270,
    "upper": 944,
    "total": 2214
  },
  {
    "species": "Saccopteryx bilineata",
    "lower": 1018,
    "upper": 3512,
    "total": 4530
  },
  {
    "species": "Peropteryx macrotis",
    "lower": 70,
    "upper": 4692,
    "total": 4762
  }
];
const coefficients={
  "Myotis riparius": [
    -4.66,
    -0.16
  ],
  "Pteronotus gymnonotus": [
    0.82,
    0.11
  ],
  "Pteronotus alitonus": [
    -4.51,
    -0.2
  ],
  "Cormura brevirostris": [
    2.15,
    0.16
  ],
  "Peropteryx kappleri": [
    1.51,
    -0.12
  ],
  "Peropteryx macrotis": [
    3.39,
    0.03
  ],
  "Saccopteryx bilineata": [
    -0.02,
    0.09
  ],
  "Saccopteryx leptura": [
    -0.7,
    0.02
  ]
};
function run(donor,target,coefficients){
const sum=a=>a.reduce((s,v)=>s+v,0),avg=a=>sum(a)/a.length,gen=s=>s.split(" ")[0],p=(u,l,h)=>(u+h)/(u+l+2*h);
let checks=0,maxerror=0;const near=(a,b,label,tol=1e-10)=>{let e=Math.abs(a-b);checks++;maxerror=Math.max(maxerror,e);if(!(e<=tol))throw Error(label+" "+e)};const ok=(v,label)=>{checks++;if(!v)throw Error(label)};
for(let d of donor)near(sum(d.lower)+sum(d.upper),d.total,"donor row total",0);
for(let d of target)near(d.lower+d.upper,d.total,"target row total",0);
near(sum(target.map(x=>x.lower)),3972,"target lower total",0);near(sum(target.map(x=>x.upper)),12151,"target upper total",0);
const names=new Set(donor.map(x=>x.species));ok(names.size===8,"donor unique");ok(target.filter(x=>names.has(x.species)).length===8,"match");
const logit=x=>Math.log(x/(1-x)),inv=x=>1/(1+Math.exp(-x)),clip=x=>Math.max(1e-12,Math.min(1-1e-12,x)),ranks=x=>x.map(v=>1+x.filter(y=>y<v).length+.5*(x.filter(y=>y===v).length-1));
const corr=(x,y)=>{let mx=avg(x),my=avg(y);return sum(x.map((v,i)=>(v-mx)*(y[i]-my)))/Math.sqrt(sum(x.map(v=>(v-mx)**2))*sum(y.map(v=>(v-my)**2)))};
function summarize(rows){
 let mu=avg(rows.map(r=>r.pD));let guild=Object.fromEntries([...new Set(rows.map(x=>x.guild))].map(g=>[g,avg(rows.filter(x=>x.guild===g).map(x=>x.pD))]));
 let metric=key=>{let preds=rows.map(r=>key==="D"?r.pD:key==="N"?mu:guild[r.guild]);let errors=rows.map((r,i)=>(r.pT-preds[i])**2);let ce=rows.map((r,i)=>-r.pT*Math.log(clip(preds[i]))-(1-r.pT)*Math.log(1-clip(preds[i])));return {mse:avg(errors),ce:avg(ce),accuracy:avg(rows.map((r,i)=>+(Math.sign(r.pT-.5)===Math.sign(preds[i]-.5)))),weighted_mse:sum(errors.map((v,i)=>v*rows[i].target_total))/sum(rows.map(x=>x.target_total)),preds}};
 let D=metric("D"),N=metric("N"),G=metric("G");return {n:rows.length,mean_donor:mu,mean_target:avg(rows.map(x=>x.pT)),mean_difference:avg(rows.map(x=>x.pT-x.pD)),mean_abs_difference:avg(rows.map(x=>Math.abs(x.pT-x.pD))),spearman:corr(ranks(rows.map(x=>x.pD)),ranks(rows.map(x=>x.pT))),D,N,G,skill_D_vs_N:1-D.mse/N.mse,skill_G_vs_N:1-G.mse/N.mse,ce_gain_D:N.ce-D.ce};
}
function bounds(x,K){let a=x/(x+K*(1-x)),b=K*x/(K*x+1-x);if(x>0&&x<1){near(a,inv(logit(x)-Math.log(K)),"lo");near(b,inv(logit(x)+Math.log(K)),"hi")};return [a,b]}
let arms=[];
for(let context of ["primary","secondary","edge","pooled"])for(let h of [.5,0,1]){
 const index={secondary:0,edge:1,primary:2}[context];let rows=donor.map(d=>{let t=target.find(x=>x.species===d.species),du=context==="pooled"?sum(d.upper):d.upper[index],dl=context==="pooled"?sum(d.lower):d.lower[index],pD=p(du,dl,h),pT=p(t.upper,t.lower,h);return {species:d.species,guild:d.guild,donor_lower:dl,donor_upper:du,target_lower:t.lower,target_upper:t.upper,target_total:t.total,pD,pT,delta:pT-pD,Kmin:Math.exp(Math.abs(logit(pD)-logit(pT))/2)}});
 let summary=summarize(rows);
 const Kresults=[1,1.5,2,3,4].map(K=>{let rr=rows.map(r=>{let D=bounds(r.pD,K),T=bounds(r.pT,K);let dir=T[0]>D[1]+1e-12?"target_higher":D[0]>T[1]+1e-12?"target_lower":"overlap";let rev=(D[0]>.5&&T[1]<.5)||(D[1]<.5&&T[0]>.5);if(Number.isFinite(r.Kmin))ok((dir!=="overlap")===(r.Kmin>K+1e-10),"Kmin check");return {species:r.species,D,T,dir,robust_sign_reversal:rev}});
 let edge=rr.filter((r,i)=>rows[i].guild==="edge"),other=rr.filter((r,i)=>rows[i].guild!=="edge");return {K,higher:rr.filter(x=>x.dir==="target_higher").length,lower:rr.filter(x=>x.dir==="target_lower").length,overlap:rr.filter(x=>x.dir==="overlap").length,reversals:rr.filter(x=>x.robust_sign_reversal).map(x=>x.species),target_edge_difference:[avg(edge.map(x=>x.T[0]))-avg(other.map(x=>x.T[1])),avg(edge.map(x=>x.T[1]))-avg(other.map(x=>x.T[0]))],rows:rr}});
 let loo=[...new Set(rows.map(x=>gen(x.species)))].map(g=>({exclude:g,...summarize(rows.filter(x=>gen(x.species)!==g))}));
 arms.push({context,h,rows,summary,Kresults,loo});
}
let temporal=Object.entries(coefficients).map(([species,[above,inter]])=>{let a=2.06+above,b=-.28+inter,c=-a/b;return {species,a,b,rate_ratios:[0,6,12].map(t=>Math.exp(a+b*t)),two_endpoint_shares:[0,6,12].map(t=>inv(a+b*t)),crossing_hour:c>=0&&c<=12?c:null}});
return {checks,maxerror,target_totals:[sum(target.map(x=>x.lower)),sum(target.map(x=>x.upper))],arms,temporal};
}
if(require.main===module)console.log(JSON.stringify(run(donor,target,coefficients),null,2));
module.exports={run,donor,target,coefficients};
