// Amanã exploratory, 2026-12-08. Source: Pereira et al. 2010 DOI 10.1093/czoolo/56.4.469, Annex I pp. 477–478, HTML transcriptions on ResearchGate and Academia.edu. PDF visual verification unavailable. Low-water only; columns TF lower/upper, VZ lower/upper, IG lower/upper. Names follow printed taxa (Artibeus concolor abbreviated from Artibeus (Koopmania) concolor). Counts are pooled by forest type, not site replicates. FG1 roster is from prospective/macro_layered_sdm/fg1_fruit_guild_macro.py, based on Marques et al. 2012 DOI 10.3161/150811012X654862 (same campaign; not independent). Genus roster is a post-hoc sensitivity. OR is a relative capture-odds ratio, not actual height or resource use; effort cancels only if shared multiplicatively by both groups. No causal test, no individual tracking, no p-values. A zero cell yields null rather than arbitrary correction. Existing B58G plant geography is WGSRPD area-level presence, not site fruit availability. 
const rows={
  "Carollia brevicauda": [
    5,
    0,
    0,
    0,
    0,
    0
  ],
  "Carollia castanea": [
    7,
    0,
    0,
    0,
    0,
    0
  ],
  "Carollia perspicillata": [
    30,
    1,
    23,
    5,
    37,
    16
  ],
  "Rhinophylla pumilio": [
    17,
    1,
    0,
    0,
    0,
    1
  ],
  "Artibeus cinereus": [
    0,
    0,
    0,
    0,
    0,
    0
  ],
  "Artibeus concolor": [
    1,
    2,
    0,
    1,
    0,
    1
  ],
  "Artibeus glaucus": [
    1,
    3,
    0,
    1,
    0,
    0
  ],
  "Artibeus gnomus": [
    0,
    0,
    0,
    0,
    0,
    1
  ],
  "Artibeus phaeotis": [
    0,
    1,
    0,
    0,
    0,
    0
  ],
  "Artibeus watsoni": [
    1,
    2,
    0,
    0,
    0,
    2
  ],
  "Artibeus obscurus": [
    10,
    3,
    0,
    0,
    9,
    3
  ],
  "Artibeus lituratus": [
    1,
    0,
    0,
    2,
    1,
    0
  ],
  "Artibeus planirostris": [
    5,
    5,
    74,
    37,
    8,
    10
  ],
  "Platyrrhinus helleri": [
    1,
    0,
    6,
    13,
    2,
    2
  ],
  "Uroderma bilobatum": [
    2,
    0,
    0,
    1,
    1,
    7
  ],
  "Vampyriscus brocki": [
    2,
    9,
    0,
    0,
    0,
    0
  ],
  "Sturnira tildae": [
    7,
    0,
    0,
    0,
    2,
    1
  ]
};
const C=["Platyrrhinus helleri","Vampyriscus brocki","Uroderma bilobatum","Artibeus planirostris","Artibeus lituratus","Artibeus obscurus"];
const U=["Rhinophylla pumilio","Carollia castanea","Sturnira tildae","Carollia perspicillata"];
function calc(C,U,rows){return ["terra_firme","varzea","igapo"].map((habitat,i)=>{const t=(s,j)=>s.reduce((a,k)=>a+rows[k][2*i+j],0);const lowerC=t(C,0),upperC=t(C,1),lowerU=t(U,0),upperU=t(U,1);const or=[lowerC,upperC,lowerU,upperU].every(n=>n>0)?upperC*lowerU/(lowerC*upperU):null;return {habitat,lowerC,upperC,lowerU,upperU,OR:or,canopy_fraction_C:lowerC+upperC?upperC/(lowerC+upperC):null,canopy_fraction_U:lowerU+upperU?upperU/(lowerU+upperU):null};})}
function run(rows,C,U){const genus=(s)=>s.split(" ")[0];const fixed=calc(C,U,rows);return {status:"EXPLORATORY_SAME_CAMPAIGN",fixed_FG1:fixed,genus_sensitivity:calc(Object.keys(rows).filter(s=>["Artibeus","Platyrrhinus","Uroderma"].includes(genus(s))),Object.keys(rows).filter(s=>["Carollia","Rhinophylla"].includes(genus(s))),rows),same_pair:calc(["Artibeus planirostris"],["Carollia perspicillata"],rows),omit_species:Object.fromEntries([...C,...U].map(s=>[s,calc(C.filter(k=>k!==s),U.filter(k=>k!==s),rows)]))};}
const result=run(rows,C,U);
console.log(JSON.stringify(result,null,2));
