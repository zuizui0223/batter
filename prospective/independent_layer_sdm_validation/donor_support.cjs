const fs=require("node:fs"),crypto=require("node:crypto");
const pins=["e9957841a9ab9ebff52fda039146537c311adb94","2e86190c28c8dafaadb66b6570803d0029a15b12","a6ea90ea7cad52eb83c233bbd9b41220f2217b1f","2f30a2b834d62ff4ae92b66b7622a79f38bcf6fe"];
const run=function run(A,G,H,P){
const csv=s=>{let [h,...l]=s.trim().split(/\r?\n/).map(x=>x.split(","));return l.map(v=>Object.fromEntries(h.map((k,i)=>[k,v[i]])))},uniq=a=>[...new Set(a)],group=(a,f)=>{const m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},hist=a=>{let m={};for(let x of a)m[x]=(m[x]??0)+1;return m},assert=(x,m)=>{if(!x)throw Error(m)};
let parents=new Map(csv(P).map(r=>[r.parent,+r.fine_cells])),rows=csv(H),by=group(rows,r=>r.parent);assert(by.size===491&&rows.length===10563,"frozen support");
let arms={};
for(let cut of [5,10]){
let a=G.arms["capture_"+cut],donors=[...group(a.donor_panel_rows,r=>r.panel)].map(([p,rs])=>({p,forest:rs[0].forest,S:new Set(rs.map(x=>x.species).filter(s=>G.traits[s]&&a.known[s]?.eligible&&A.species[s]))}));
let data=[];
for(let [parent,rr] of by){let S=rr.map(r=>r.species).filter(s=>a.known[s]?.eligible&&A.species[s]),T=S.filter(s=>G.traits[s]),R=[];
for(let i=0;i<donors.length;i++)for(let j=i+1;j<donors.length;j++)if(donors[i].forest!==donors[j].forest){let v=T.filter(s=>donors[i].S.has(s)&&donors[j].S.has(s));R.push(v)}
let best=Math.max(0,...R.map(v=>v.length)),valid=R.filter(r=>r.length>=5),ft=uniq(valid.flat());data.push({parent:+parent,fine_cells:parents.get(parent),known_n:S.length,trait_n:T.length,max_matched_donor_n:best,fd_potential:best>=5,eligible_species:S,fd_possible_species:ft})
}
let n=(fn)=>data.filter(fn).length,f=(fn)=>data.filter(fn).reduce((s,x)=>s+x.fine_cells,0);
arms[cut]={known_taxa:uniq(data.flatMap(r=>r.eligible_species)).length,trait_taxa:uniq(data.flatMap(r=>r.eligible_species.filter(s=>G.traits[s]))).length,possible_fd_taxa:uniq(data.flatMap(r=>r.fd_possible_species)),parents_known3:n(r=>r.known_n>=3),fine_known3:f(r=>r.known_n>=3),parents_trait5:n(r=>r.trait_n>=5),fine_trait5:f(r=>r.trait_n>=5),parents_two_donor5:n(r=>r.fd_potential),fine_two_donor5:f(r=>r.fd_potential),matched_donor_max_hist:hist(data.map(r=>r.max_matched_donor_n)),ledger:data}
}
return {classification:"Outcome-free upper bound from frozen atlas roster and historical donor coverage; no target captures, no observed validation, not sampling probability.",arms};
};
const args=process.argv.slice(2);if(args.length!==4)throw Error("Usage: node donor_support.cjs ATLAS_LOCK G1_LOCK H.csv parents.csv");let s=args.map((p,i)=>{let b=fs.readFileSync(p);if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==pins[i])throw Error("blob mismatch");return b.toString("utf8")});console.log(JSON.stringify(run(JSON.parse(s[0]),JSON.parse(s[1]),s[2],s[3]),null,2));
