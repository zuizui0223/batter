// Node 18+, no dependencies; run inside repository with source commit available.
const {execFileSync}=require("node:child_process");
function parse(s){let rows=[],row=[],v="",q=false;for(let i=0;i<s.length;i++){const c=s[i];if(q){if(c==='"'){if(s[i+1]==='"'){v+='"';i++}else q=false}else v+=c}else if(c==='"')q=true;else if(c===','){row.push(v);v=""}else if(c==='\n'){row.push(v.replace(/\r$/,""));rows.push(row);row=[];v=""}else v+=c}if(q)throw Error("quote");if(row.length||v){row.push(v.replace(/\r$/,""));rows.push(row)}const h=rows.shift();return rows.filter(r=>r.length>1||r[0]!=="").map(r=>{if(r.length!==h.length)throw Error("width");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
function support(s){if(!s.upper)return{status:"UNKNOWN_SUPPORT"};const [u0,u1]=s.upper,lo=Math.max(u1,s.lower?2*s.lower[1]:0),hi=2*u0,strict=!!s.lower&&lo===2*s.lower[1];const status=lo>hi||(lo===hi&&strict)?"NO_COMMON_H":lo===hi?"POINT_ONLY":s.lower?"INTERVAL_POSSIBLE":"UPPER_ONLY_INTERVAL_POSSIBLE";return{status,H_min:lo,H_min_open:strict,H_max:hi,local_H_verified:false}}
function direct(H,low,up){return H>0&&(!low||(low[0]>=0&&low[1]<H/2))&&up[0]>=H/2&&up[1]<=H}
function gate(row){const {low,up,H,effortLow,effortHigh,locallyMeasured,pairedPointTime,verifiedEffort}=row;const interval=a=>Array.isArray(a)&&a.length===2&&a.every(Number.isFinite)&&a[0]>=0&&a[1]>=a[0];if(!interval(low)||!interval(up)||!interval(H)||H[0]<=0||!locallyMeasured||!pairedPointTime||!verifiedEffort||![effortLow,effortHigh].every(e=>Number.isFinite(e)&&e>0))return false;return low[1]<H[0]/2&&up[1]<=H[0]&&up[0]>=H[1]/2}
function run(data,registry){
const d=Object.fromEntries(Object.entries(data).map(([k,v])=>[k,parse(v)]));const ints=x=>x!==""&&Number.isInteger(+x)&&+x>=0;const exact=x=>/^[a-z]+_[a-z]+$/.test(x);const valid=(r,a,b)=>exact(r.species)&&ints(r[a])&&ints(r[b])&&+r[a]+ +r[b]>=5;
const wing=new Set(d.wings.filter(r=>["AR","WL_N_m2","mass_g_physical"].every(k=>r[k]!==""&&Number.isFinite(+r[k])&&+r[k]>0)&&["A","Ar","G","S"].includes(r.foraging_stratum)).map(r=>r.id));
const studies=new Set(d.effort.map(r=>r.study));const rec=d.records.filter(r=>r.above_canopy==="False"&&r.method==="net"&&r.unit==="captures"&&studies.has(r.study)&&valid(r,"lower","upper"));const site=new Set(d.sites.map(r=>r.forest));const field=d.field.filter(r=>r.method==="capture"&&r.tree_match==="True"&&site.has(r.forest)&&valid(r,"low","high"));
const stats=rows=>({rows:rows.length,taxa:new Set(rows.map(r=>r.species)).size,wing_rows:rows.filter(r=>wing.has(r.species)).length,wing_taxa:new Set(rows.filter(r=>wing.has(r.species)).map(r=>r.species)).size});
const effortRows=Array.from(studies).sort().map(study=>{const s=registry.find(r=>r.study===study);return{study,forest:s.forest,...support(s),...stats(rec.filter(r=>r.study===study)),primary_admitted:false}});
const relevant=registry.filter(r=>["Bernard","Gregorin","Franco-Guayazan","Mesa Velasquez"].includes(r.study));
const atlasRows=[...site].sort().map(forest=>{const s=relevant.find(r=>r.forest===forest);return{forest,study:s?.study??null,...(s?support(s):{status:"UNKNOWN_SOURCE_BOUND"}),...stats(field.filter(r=>r.forest===forest)),primary_admitted:false}});
const countBy=(rows,key)=>Object.fromEntries([...new Set(rows.map(r=>r.status))].map(status=>{const a=rows.filter(r=>r.status===status);return[status,{forests:a.length,rows:a.reduce((s,r)=>s+r.rows,0),wing_rows:a.reduce((s,r)=>s+r.wing_rows,0)}]}));
let checks=0;
for(const s of registry){if(!s.upper)continue;const a=support(s);let hs=[a.H_min,a.H_max,(a.H_min+a.H_max)/2,a.H_min-.001,a.H_max+.001,...Array.from({length:801},(_,i)=>i/10)];for(const h of hs){const pred=h>0&&(a.H_min_open?h>a.H_min:h>=a.H_min)&&h<=a.H_max;if(pred!==direct(h,s.lower,s.upper))throw Error("geometry mismatch "+s.study+" "+h);checks++}}
const cases=[
[{low:[0,3],up:[12,18],H:[20,22],effortLow:1,effortHigh:1,locallyMeasured:true,pairedPointTime:true,verifiedEffort:true},true],
[{low:[0,3],up:[10,20],H:[20,20],effortLow:1,effortHigh:1,locallyMeasured:true,pairedPointTime:true,verifiedEffort:true},true],
[{low:[0,3],up:[10,20],H:[19.9,20.1],effortLow:1,effortHigh:1,locallyMeasured:true,pairedPointTime:true,verifiedEffort:true},false],
[{low:[0,3],up:[12,18],H:[20,22],effortLow:1,effortHigh:1,locallyMeasured:false,pairedPointTime:true,verifiedEffort:true},false],
[{low:[0,10],up:[12,18],H:[20,22],effortLow:1,effortHigh:1,locallyMeasured:true,pairedPointTime:true,verifiedEffort:true},false],
[{low:[0,3],up:[12,18],H:[20,22],effortLow:1,effortHigh:0,locallyMeasured:true,pairedPointTime:true,verifiedEffort:true},false]];
for(const [row,expected] of cases){if(gate(row)!==expected)throw Error("gate unit");checks++}
return{status:"LOCAL_GEOMETRY_ADMISSION_STOP",registry:registry.map(s=>({...s,...support(s),primary_admitted:false})),effort_archive:{overall:stats(rec),forests:effortRows,by_status:countBy(effortRows)},atlas_archive:{overall:stats(field),forests:atlasRows,by_status:countBy(atlasRows)},new_primary_admitted:0,model_scores_computed:false,independent_rule_checks:checks,limits:["Archives overlap; do not sum counts across them.","Common-H feasibility refers to pooled stated placement bounds, not impossibility with per-point H.","Source-level atlas assignment to Bernard/Gregorin uses archived forest provenance; any individual record crosswalk still requires verification.","No new site-level canopy measurements; no independent tree or source-raster re-extraction.","Registry source summaries and prior source audits, not raw source data for new candidates."]}
}
const registry=[
  {
    "study": "Bernard",
    "forest": "BDFFP",
    "lower": [
      0,
      2.5
    ],
    "upper": [
      17,
      30
    ],
    "typical_canopy": [
      30,
      37
    ],
    "source": "https://doi.org/10.1017/S0266467401001079",
    "note": "Study area canopy range, not paired net-level measurement; ground effort includes gap and non-gap nets."
  },
  {
    "study": "Ingle",
    "forest": "Makiling",
    "lower": [
      0,
      3
    ],
    "upper": [
      3,
      16
    ],
    "typical_canopy": [
      25,
      25
    ],
    "source": "https://www.philippinemammalproject.com/uploads/1/3/6/3/136372704/ingle__1993_.vertical_stratification_of_bats_in_a_philippine_rainforest.pdf",
    "note": "25 m approximate in valleys/slopes; ridges lower. Gap upper nets vs mostly closed-canopy lower nets; not paired throughout."
  },
  {
    "study": "Duya",
    "forest": "Palanan",
    "lower": null,
    "upper": [
      15,
      25
    ],
    "source": "https://doi.org/10.3161/15081109ACC2017.19.2.007",
    "note": "Pinned source audit reports upper bounds; lower endpoints unverified in this audit; no local height matching."
  },
  {
    "study": "Gregorin",
    "forest": "RioDoce",
    "lower": null,
    "upper": null,
    "source": "https://doi.org/10.1017/S026646741700027X",
    "note": "11–19.5 m are maximum net placement heights, not complete capture height supports. Do not convert to an interval."
  },
  {
    "study": "Franco-Guayazan",
    "forest": "Mocoa",
    "lower": [
      0,
      3
    ],
    "upper": [
      10,
      20
    ],
    "source": "https://doi.org/10.31687/saremMN.26.33.01.09.e1131",
    "note": "Prior source-audited counts pooled three conglomerates. Each layer 648 net-hours; no paired local H."
  },
  {
    "study": "Mesa Velasquez",
    "forest": "Caparu",
    "lower": null,
    "upper": [
      10,
      30
    ],
    "source": "https://hdl.handle.net/1992/21935",
    "note": "Prior source-audited table pooled three vegetation units; 782 net-hours per layer. Lower ground category but precise endpoints not verified."
  },
  {
    "study": "Pereira et al. 2010",
    "forest": null,
    "lower": [
      0,
      3
    ],
    "upper": [
      17,
      35
    ],
    "source": "https://doi.org/10.1093/czoolo/56.4.469",
    "note": "Ten sites (4 terra firme, 3 varzea, 3 igapo), Annex I pools by habitat/season; canopy not sampled in two flooded habitats during high water. Same Amanã region as previous sources; do not count as independent until reconciled. No exact site-level count acquisition."
  },
  {
    "study": "Erasmy et al. 2021",
    "forest": null,
    "lower": [
      1.6,
      4.2
    ],
    "upper": [
      13.1,
      26.6
    ],
    "source": "https://doi.org/10.1002/ece3.8363",
    "note": "Range of recorder heights over subplots; not continuous sampled air volume. Midstratum 9–12.8 m. Actual raw dataset https://doi.org/10.5061/dryad.cjsxksn6m not retrieved; potentially resolvable with subplot-level matching."
  },
  {
    "study": "Ellerbrok et al. 2022",
    "forest": null,
    "lower": null,
    "upper": null,
    "source": "https://doi.org/10.5061/dryad.m0cfxpp66",
    "note": "24 forests, recorder heights approximately 2.5 and 4–22 m, measured local canopy; public spreadsheets identify three guilds, not verified species-level layer counts. Prior data-access stop. Not species model input."
  },
  {
    "study": "Porto Supi et al. 2025",
    "forest": "SaltoMorato",
    "lower": null,
    "upper": null,
    "source": "https://github.com/karolportosupi/Bat-fruit-interaction/blob/3d4ede895b9c5c2b9419f94458e3badb7440d932/Morcegos_por_estrato.txt",
    "note": "Retrieved pinned text blob fd637da177906e435c3648d28320489153675774: 26 species×stratum labels, 9 nominal taxa, no counts, net-specific height or effort; same forest as prior capture study. Not new independent counts."
  }
];
const ref="33d12d9e6f2ca8b5082a66dbca14a04d84a336f9",files={
  "records": {
    "path": "prospective/macro_community_fd/wing_call_transfer/multicontinent_observed_strata/records.csv",
    "blob": "8c8aa538c031709a78e00c2018c11d683bb769c8"
  },
  "wings": {
    "path": "prospective/macro_community_fd/wing_call_transfer/outputs/macro_foraging_wings/species.csv",
    "blob": "5799ff9d0e37a71eeccc932526c839be2c890889"
  },
  "effort": {
    "path": "prospective/macro_community_fd/wing_call_transfer/multicontinent_observed_strata/forest_effort.csv",
    "blob": "73697fdbe0eaafc15cbdc2eae611c7fbb9bb848e"
  },
  "field": {
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv",
    "blob": "e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
  },
  "sites": {
    "path": "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/sdm_forest_inputs.csv",
    "blob": "b896c98dd12d178db2e20c13fd8c50f629b41c43"
  }
};
const data={};for(const [k,f] of Object.entries(files)){const loc=ref+":"+f.path;const h=execFileSync("git",["rev-parse",loc],{encoding:"utf8"}).trim();if(h!==f.blob)throw Error(k+" source hash");data[k]=execFileSync("git",["show",loc],{encoding:"utf8",maxBuffer:1e7})};console.log(JSON.stringify(run(data,registry),null,2));
