const {execFileSync}=require('child_process'),crypto=require('crypto');
const pins=[{"ref":"2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","blob":"e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json","blob":"b55265000636c27c0385b86e3c3805ff57fc660c"},{"ref":"d2c5cd72950225e32e5fd27b936d37399b3d9524","path":"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_INPUT_20261205.json","blob":"5de1ad8d9c84116a60469168f30d7e85d203c71d"},{"ref":"5be77e00640d04a0edfdceff4b43a97317a867a4","path":"prospective/independent_layer_sdm_validation/B0_HISTORICAL_SCORE_READBACK.json","blob":"e6e2b526e508d4a2b0783ecd5bade150fff77acf"}];
const run=function run(src){
const assert=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce((x,y)=>x+y,0),avg=a=>sum(a)/a.length,uniq=a=>[...new Set(a)],group=(a,k)=>{let m=new Map;for(let r of a){let v=k(r);if(!m.has(v))m.set(v,[]);m.get(v).push(r)}return m},sig=x=>1/(1+Math.exp(-x)),pkey=r=>r.forest+"@"+r.condition;
let [header,...lines]=src[0].trim().split(/\r?\n/).map(x=>x.split(","));let raw=lines.map(x=>{assert(x.length===header.length,"CSV shape");let r=Object.fromEntries(header.map((h,i)=>[h,x[i]]));for(let k of ["low","high","records","effort_ratio"])r[k]=r[k]===""?NaN:+r[k];return r});assert(raw.length===594,"archive");assert(uniq(raw.map(r=>[r.method,pkey(r),r.species].join("|"))).length===594,"duplicates");
let t=JSON.parse(src[1]).full.scaled,j=JSON.parse(src[2]),traits=Object.fromEntries(j.traits.map(r=>[r.species,{digit:[t[r.species][3],t[r.species][4]],pf:t[r.species][1]}]));assert(Object.keys(traits).length===29,"trait count");
let expected=JSON.parse(src[3]).scenarios,audit={fits:0,max_gradient:0,max_iterations:0,score_checks:0,max_score_error:0};
function fit(a){
let sp=group(a,r=>r.species),pan=group(a,pkey),s=new Map([...sp.keys()].map(k=>[k,0])),p=new Map([...pan.keys()].map(k=>[k,0])),b=avg(a.map(r=>r.y)),it=0,g=Infinity;
for(;it<20000;it++){
b=avg(a.map(r=>r.y-s.get(r.species)-p.get(pkey(r))));
for(let [k,v] of sp)s.set(k,sum(v.map(r=>r.y-b-p.get(pkey(r))))/(v.length+1));
for(let [k,v] of pan)p.set(k,sum(v.map(r=>r.y-b-s.get(r.species)))/(v.length+1));
let e=r=>b+s.get(r.species)+p.get(pkey(r))-r.y;
g=Math.max(Math.abs(sum(a.map(e))),...Array.from(sp,([k,v])=>Math.abs(sum(v.map(e))+s.get(k))),...Array.from(pan,([k,v])=>Math.abs(sum(v.map(e))+p.get(k))));
if(g<1e-9)break;
}
assert(g<1e-8,"fit convergence");audit.fits++;audit.max_gradient=Math.max(audit.max_gradient,g);audit.max_iterations=Math.max(audit.max_iterations,it+1);return {b,s,p,g};
}
function tv(y){let q=y.map(sig),h=sum(q),l=q.length-h;return .5*sum(q.map(x=>Math.abs(x/h-(1-x)/l)))}
function metric(rows,pred){let y=rows.map(r=>r.y),d=[],rank=[];for(let i=0;i<rows.length;i++)for(let k=i+1;k<rows.length;k++){let a=y[i]-y[k],b=pred[i]-pred[k];d.push(Math.abs(a-b));rank.push(Math.abs(a)<1e-10||Math.abs(b)<1e-10?.5:+(a*b>0))}
return {mse:avg(y.map((v,i)=>(v-pred[i])**2)),gap_mae:avg(d),rank:avg(rank),ce:avg(rows.map((r,i)=>{let z=pred[i]+Math.log(r.effort_ratio);return Math.max(z,0)+Math.log1p(Math.exp(-Math.abs(z)))-r.high/r.records*z})),tv_mae:Math.abs(tv(y)-tv(pred))}}
let arms={};for(let method of ["capture","acoustic"])for(let cutoff of [5,10]){
let a=raw.filter(r=>r.method===method&&r.records>=cutoff&&r.tree_match==="True"&&r.forest!=="PedrasGrandes"&&Number.isInteger(r.high)&&Number.isInteger(r.low)&&r.high>=0&&r.low>=0&&r.high+r.low===r.records&&r.effort_ratio>0).map(r=>{let n=Math.min(30,r.records);return {...r,y:Math.log((n*r.high/r.records+.5)/(n*r.low/r.records+.5)/r.effort_ratio)}});
let gp=group(a,pkey);a=a.filter(r=>gp.get(pkey(r)).length>=2);for(let g of group(a,pkey).values())assert(uniq(g.map(r=>r.effort_ratio)).length===1,"shared effort");
let scores=[],targets=[];for(let [forest,test] of group(a,r=>r.forest)){
let train=a.filter(r=>r.forest!==forest),model=fit(train),donors=group(train,r=>r.species);
for(let [panel,rows] of group(test,pkey)){let e=rows.filter(r=>uniq((donors.get(r.species)||[]).map(x=>x.forest)).length>=2).sort((x,y)=>x.species<y.species?-1:x.species>y.species?1:0);if(e.length<3)continue;targets.push(...e);scores.push({forest,panel,M0:metric(e,e.map(()=>model.b)),M1:metric(e,e.map(r=>model.b+model.s.get(r.species)))})}}
const key=method+"_"+cutoff,ref=expected[key].cold_folds;
assert(uniq(scores.map(s=>s.forest)).length===ref.forests&&uniq(targets.map(r=>r.species)).length===ref.taxa&&targets.length===ref.unique_panel_species&&scores.length===ref.folds,"historical support");
let score={};for(let m of ["M0","M1"]){score[m]={};for(let k of ["mse","gap_mae","rank","ce","tv_mae"]){let v=avg([...group(scores,s=>s.forest).values()].map(g=>avg(g.map(s=>s[m][k]))));let err=Math.abs(v-ref.scores[m][k]);audit.score_checks++;audit.max_score_error=Math.max(audit.max_score_error,err);assert(err<1e-9,"historical score "+key+" "+m+" "+k);score[m][k]=v}}
let full=fit(a),sp=group(a,r=>r.species),known={};for(let [s,rs] of sp){let forests=uniq(rs.map(r=>r.forest)).sort(),z=full.b+full.s.get(s);known[s]={donor_forests:forests,donor_n:forests.length,coefficient:full.s.get(s),logit_equal_effort:z,q_equal_effort:sig(z),eligible:forests.length>=2,trait_complete:Object.hasOwn(traits,s)}}
let eligible=Object.entries(known).filter(([_,r])=>r.eligible);
arms[key]={training:{rows:a.length,forests:uniq(a.map(r=>r.forest)).length,panels:group(a,pkey).size,taxa:sp.size},historical_cold_refit:score,intercept:full.b,neutral_q:sig(full.b),eligible_known_taxa:eligible.length,eligible_trait_complete:eligible.filter(([_,v])=>v.trait_complete).length,known,training_panel_coefficients:Object.fromEntries(full.p),donor_panel_rows:a.map(r=>({forest:r.forest,panel:pkey(r),species:r.species,low:r.low,high:r.high,effort:r.effort_ratio,corrected_logit:r.y,q_equal_effort:sig(r.y)}))};
}
assert(arms.capture_5.training.rows===231&&arms.acoustic_5.training.rows===76,"primary archive counts");
return {classification:"Historical G1 refit and frozen full-training comparator; no new target outcomes, no new atlas fit or independent validation.",audit,traits,arms};
};
const src=pins.map(p=>{const b=execFileSync('git',['show',p.ref+':'+p.path],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==p.blob)throw Error('blob mismatch');return b.toString('utf8')});
console.log(JSON.stringify({...run(src),pins},null,2));
