// Table 2 in Siemers et al. 2001, DOI 10.1242/jeb.204.22.3843. Mean-dB derived power indices, not isolated target power.
const data=[
  {
    "surface": "air",
    "orientation": 90,
    "empty": 27.11,
    "target": 38
  },
  {
    "surface": "smooth linoleum",
    "orientation": 90,
    "empty": 36.47,
    "target": 44.75
  },
  {
    "surface": "smooth linoleum",
    "orientation": 45,
    "empty": 36.47,
    "target": 41.37
  },
  {
    "surface": "smooth linoleum",
    "orientation": 0,
    "empty": 36.47,
    "target": 38.29
  },
  {
    "surface": "clutter screen",
    "orientation": 90,
    "empty": 49.01,
    "target": 49.06
  }
];
const run=function run(d){let p=x=>10**(x/10),a=d[0];return d.map(x=>({...x,delta_db:x.target-x.empty,with_without_power_ratio:p(x.target-x.empty),fractional_increment:p(x.target-x.empty)-1,relative_air_with_power:p(x.target-a.target),relative_air_background_power:p(x.empty-a.empty),relative_air_contrast:p((x.target-x.empty)-(a.target-a.empty))}))};
console.log(JSON.stringify(run(data),null,2));
