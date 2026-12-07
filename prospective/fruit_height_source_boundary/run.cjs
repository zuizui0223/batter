const input=[
  {
    "orchard": "Calebasses",
    "crop": "lychee",
    "bat_tall": 9.4,
    "bat_small": 0.1,
    "bird_tall": 3.2,
    "bird_small": 1.5
  },
  {
    "orchard": "Constance",
    "crop": "lychee",
    "bat_tall": 15,
    "bat_small": 5.3,
    "bird_tall": 6.7,
    "bird_small": 12.2
  },
  {
    "orchard": "mango orchard",
    "crop": "mango",
    "bat_tall": 31.3,
    "bat_small": 0.4,
    "bird_tall": 13.2,
    "bird_small": 50.5
  }
];
function calculate(data){const rows=data.map(a=>{let bat=a.bat_tall-a.bat_small,bird=a.bird_tall-a.bird_small,D=bat-bird;return{...a,bat_difference:bat,bird_difference:bird,contrast:D,rounding_bounds:[D-.2,D+.2],per_height_class_reattribution_bound:(D-.2)/4};});const mean=g=>Object.fromEntries(["bat_difference","bird_difference","contrast"].map(k=>[k,g.reduce((s,v)=>s+v[k],0)/g.length]));return{rows,mean_lychee:mean(rows.filter(x=>x.crop==="lychee")),mean_all:mean(rows)}}
console.log(JSON.stringify(calculate(input),null,2));
