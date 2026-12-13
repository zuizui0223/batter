// Reconstruct conservative integer ranges (not raw counts) from printed percentages.
// Usage: node verify_bounds.cjs from any directory. No ecological fit.
const fs=require("node:fs"),path=require("node:path");
const read=f=>fs.readFileSync(path.join(__dirname,f),"utf8").trim().split(/\r?\n/).slice(1).map(l=>l.split(","));
function getBounds(pcts,N){
 const r=pcts.map(k=>[Math.max(0,Math.ceil((2*k-1)*N/2000)),Math.min(N,Math.floor((2*k+1)*N/2000))]);const l=r.reduce((s,x)=>s+x[0],0),h=r.reduce((s,x)=>s+x[1],0);
 if(l>N||h<N)throw Error("infeasible column");
 return r.map(([a,b])=>[Math.max(a,N-(h-b)),Math.min(b,N-(l-a))]);
}
const meta=read("andreozzi_detector_totals.csv"),p=read("andreozzi_composition.csv"),saved=read("andreozzi_count_bounds.csv");
if(meta.length!==10||p.length!==130||saved.length!==130)throw Error("shape");
let sums=[4,5,6,7].map(k=>meta.reduce((s,r)=>s+Number(r[k]),0));
if(String(sums)!=="1413,104596,1042,86131")throw Error("margins");
let checked=0;
for(const m of meta){const key=r=>r[0]===m[0]&&r[1]===m[1],rows=p.filter(key),s=saved.filter(key);
if(rows.length!==13||s.length!==13)throw Error("roster");const a=getBounds(rows.map(r=>+r[4]),+m[5]),b=getBounds(rows.map(r=>+r[4]),+m[7]);
for(let i=0;i<13;i++){if(rows[i][2]!==s[i][2]||String([+rows[i][4],...a[i],...b[i]])!==String(s[i].slice(3,8).map(Number)))throw Error("bounds mismatch");checked++;}}
console.log(JSON.stringify({checked,sums,exact_all:saved.filter(r=>r[4]===r[5]).length,exact_filtered:saved.filter(r=>r[6]===r[7]).length}));
