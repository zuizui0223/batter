// V57 offline replay. Usage: node macro_fd_v57_observed_pair_portability.mjs records.csv output.json
import fs from 'node:fs';
import crypto from 'node:crypto';
const raw=fs.readFileSync(process.argv[2]);
const digest=crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex');
if(digest!=='8c8aa538c031709a78e00c2018c11d683bb769c8')throw Error('input blob mismatch');
function analyze(raw){
const need=(ok,m)=>{if(!ok)throw Error(m)};
const avg=a=>a.length?a.reduce((s,v)=>s+v,0)/a.length:null;
const group=(a,key)=>{const m=new Map();for(const x of a){const k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
const uniq=a=>new Set(a).size;
const combo=a=>a.flatMap((x,i)=>a.slice(i+1).map(y=>[x,y]));
const cols=raw.trim().split(/\r?\n/);need(cols.shift()==="continent,method,landscape,study,context,species,lower,upper,unit,above_canopy","header");
const rows=cols.map(line=>{const a=line.split(",");need(a.length===10,"fields");const [continent,method,landscape,study,context,species,lo,hi,unit,above]=a;const lower=Number(lo),upper=Number(hi);need(lo!==""&&hi!==""&&Number.isFinite(lower)&&Number.isFinite(upper)&&lower>=0&&upper>=0,"counts");need(["False","True"].includes(above),"above flag");return {continent,method,landscape,study,context,species,lower,upper,unit,above:above==="True",gid:[continent,method,unit].join("|"),cid:[continent,method,unit,landscape,study,context].join("|")}});
need(rows.length===191&&uniq(rows.map(a=>a.species))===94&&uniq(rows.map(a=>a.cid))===16&&uniq(rows.map(a=>a.study))===12&&uniq(rows.map(a=>a.landscape))===10,"roster");
need(uniq(rows.map(a=>a.cid+"|"+a.species))===191,"duplicate species context");
const eligible=rows.filter(a=>!a.above&&a.unit!=="calls_per_night");need(eligible.every(a=>Number.isInteger(a.lower)&&Number.isInteger(a.upper)),"count integer");
const summarize=cs=>{const metrics=["mse_neutral","mse_transfer","gain","sign_concordance","mean_abs_observed","mean_abs_predicted","mean_train_landscapes"];return Object.fromEntries(metrics.map(k=>[k,avg(cs.map(x=>x[k]).filter(x=>x!==null))]))};
const nested=(cs)=>{const byStudy=[...group(cs,x=>x.study).values()].map(summarize);return summarize(byStudy)};
const calc=(min,c)=>{
const arr=eligible.filter(a=>a.lower+a.upper>=min).map(a=>({...a,y:Math.log((a.upper+c)/(a.lower+c))}));
const contexts=[...group(arr,a=>a.cid).values()].map(a=>({id:a[0].cid,continent:a[0].continent,gid:a[0].gid,landscape:a[0].landscape,study:a[0].study,context:a[0].context,data:new Map(a.map(b=>[b.species,b.y]))}));
const allEligibleContexts=[...group(eligible,a=>a.cid).entries()].map(([cid,a])=>({cid,landscape:a[0].landscape,study:a[0].study,eligible_rows:a.filter(z=>z.lower+z.upper>=min).length}));
const audits=[],scored=[],predictions=[];
for(const t of contexts){
const trains=contexts.filter(a=>a.gid===t.gid&&a.landscape!==t.landscape).map(a=>({a,shared:[...t.data.keys()].filter(s=>a.data.has(s)).sort()}));
const tt=trains.filter(x=>x.shared.length>=3);
const m=new Map();
for(const {a,shared} of tt){for(const [s,u] of combo(shared)){const k=s+"|"+u;if(!m.has(k))m.set(k,[]);m.get(k).push({landscape:a.landscape,study:a.study,delta:a.data.get(s)-a.data.get(u)})}}
let ps=[];
for(const [key,ar] of m){const [s,u]=key.split("|");const pred=avg([...group(ar,x=>x.landscape).values()].map(l=>avg([...group(l,x=>x.study).values()].map(k=>avg(k.map(z=>z.delta))))));const obs=t.data.get(s)-t.data.get(u);ps.push({s,u,obs,pred,training_landscapes:uniq(ar.map(a=>a.landscape)),training_contexts:ar.length})}
const nsp=uniq(ps.flatMap(p=>[p.s,p.u]));
const admitted=nsp>=3&&ps.length>=3&&tt.length>=1;
audits.push({target:t.id,eligible_species:t.data.size,training_candidates:trains.map(x=>({context:x.a.id,shared_species:x.shared.length})),qualifying_train_contexts:tt.length,qualifying_train_landscapes:uniq(tt.map(x=>x.a.landscape)),scored_species:nsp,pairs:ps.length,admitted});
if(!admitted)continue;
const neutral=avg(ps.map(x=>x.obs**2)),transfer=avg(ps.map(x=>(x.obs-x.pred)**2));
const metrics={mse_neutral:neutral,mse_transfer:transfer,gain:neutral-transfer,sign_concordance:avg(ps.filter(x=>x.obs!==0&&x.pred!==0).map(x=>Math.sign(x.obs)===Math.sign(x.pred)?1:0)),mean_abs_observed:avg(ps.map(x=>Math.abs(x.obs))),mean_abs_predicted:avg(ps.map(x=>Math.abs(x.pred))),mean_train_landscapes:avg(ps.map(x=>x.training_landscapes))};
scored.push({id:t.id,continent:t.continent,gid:t.gid,landscape:t.landscape,study:t.study,context:t.context,scored_species:nsp,pairs:ps.length,...metrics});
predictions.push(...ps.map(x=>({target:t.id,landscape:t.landscape,...x})));
}
const lands=[...group(scored,x=>x.gid+"|"+x.landscape).values()].map(a=>({gid:a[0].gid,continent:a[0].continent,landscape:a[0].landscape,contexts:a.length,studies:uniq(a.map(x=>x.study)),...nested(a)}));
const groups=[...group(lands,x=>x.gid).values()].map(a=>({gid:a[0].gid,continent:a[0].continent,landscapes:a.length,...summarize(a)}));
const pooled=groups.length?summarize(groups):null;
const unique=[...group(lands,x=>x.continent+"|"+x.landscape).entries()];
const distinctLandscapeGains=unique.map(([key,v])=>({landscape:key,gain:avg(v.map(x=>x.gain)),method_units:v.length}));
const positiveLandscapes=distinctLandscapeGains.filter(x=>x.gain>0).length;
const loo=unique.map(([key])=>{const rem=lands.filter(a=>a.continent+"|"+a.landscape!==key);const a=[...group(rem,x=>x.gid).values()].map(summarize);return {omit:key,gain:a.length?summarize(a).gain:null}});
const nsp=uniq(predictions.flatMap(x=>[x.s,x.u])),npair=uniq(predictions.map(x=>x.s+"|"+x.u));
const minLoo=loo.length&&loo.every(x=>x.gain!==null)?Math.min(...loo.map(x=>x.gain)):null;
const gate={landscapes:unique.length>=5,continents:uniq(groups.map(g=>g.continent))>=2,species:nsp>=10,pooled_gain:pooled!==null&&pooled.gain>0,positive_landscapes:unique.length>0&&positiveLandscapes>=Math.ceil(2*unique.length/3),omit_landscape:minLoo!==null&&minLoo>0};
return {min_total:min,pseudocount:c,eligible_rows:arr.length,eligible_contexts:allEligibleContexts,support:audits,scored_contexts:scored,landscapes:lands,groups,pooled,relative_improvement_percent:pooled&&pooled.mse_neutral>0?100*pooled.gain/pooled.mse_neutral:null,scored_species:nsp,distinct_pairs:npair,scored_pair_instances:predictions.length,landscape_method_units:lands.length,unique_landscapes:unique.length,distinct_landscape_gains:distinctLandscapeGains,positive_landscape_method_units:lands.filter(x=>x.gain>0).length,positive_landscapes:positiveLandscapes,leave_one_landscape:loo,minimum_omit_gain:minLoo,gate,pass:Object.values(gate).every(Boolean),predictions};
};
const data={source_rows:rows.length,source_species:uniq(rows.map(a=>a.species)),source_contexts:uniq(rows.map(a=>a.cid)),source_studies:uniq(rows.map(a=>a.study)),source_landscapes:uniq(rows.map(a=>a.landscape)),within_forest_count_rows:eligible.length,analyses:{primary:calc(5,.5),count10:calc(10,.5),pseudocount1:calc(5,1)}};
return data;
}
fs.writeFileSync(process.argv[3],JSON.stringify(analyze(raw.toString('utf8')),null,2)+'\n');
