function run(files){
 function csv(s){let ls=s.trim().split(/\r?\n/),h=ls.shift().split(",");return ls.map(l=>{let a=l.split(",");if(a.length!==h.length)throw Error("csv width");return Object.fromEntries(h.map((k,i)=>[k,a[i]]));});}
 const [passes,prey,pred,oldScore,oldPair]=files.map(csv),mean=a=>a.reduce((s,x)=>s+x,0)/a.length,expit=x=>1/(1+Math.exp(-x)),logit=x=>Math.log(x/(1-x)),sgn=x=>Math.abs(x)<1e-12?0:Math.sign(x);
 const plots=[...new Set(prey.map(r=>r.plot))].sort(),pm=new Map(prey.map(r=>[r.plot+"|"+r.layer,r]));if(pm.size!==40||plots.length!==20)throw Error("prey support");
 const env=new Map(plots.map(plot=>{let l=pm.get(plot+"|ground"),h=pm.get(plot+"|canopy");return[plot,{r:["moths","flies"].map(k=>Math.log((+h[k]+.5)/(+l[k]+.5))),signature:[l.Mean_tree_height_m,l.Mean_basal_area_m2_ha,l.Mean_DBH_cm].join("|"),open:+h.open_sky_pct-(+l.open_sky_pct)}];}));
 const pooled=[0,1].map(k=>mean(plots.map(p=>env.get(p).r[k])));
 const count=new Map(passes.filter(r=>r.exact_species==="True").map(r=>[r.plot+"|"+r.taxon.toLowerCase().replaceAll(" ","_")+"|"+r.layer,+r.passes]));
 const dot=(x,y)=>x.reduce((s,v,i)=>s+v*y[i],0);let checks=0,maxDiff=0;function check(a,b){checks++;let d=Math.abs(a-b);maxDiff=Math.max(d,maxDiff);if(!Number.isFinite(d)||d>1e-8)throw Error("archived score mismatch "+a+" "+b);}
 function score(rows,weighted,pairOnly=false){let f=[...new Set(rows.map(r=>r.plot))],gs=[...new Set(f.map(p=>env.get(p).signature))];const by=[];
 for(const plot of f){let a=rows.filter(r=>r.plot===plot),err=a.map(r=>r.y-r.eta),shift=mean(err),common=shift*shift,center=mean(err.map(x=>(x-shift)**2)),mse=mean(err.map(x=>x*x)),logloss=mean(a.map(r=>Math.log(1+Math.exp(r.eta))-r.high/(r.low+r.high)*r.eta));check(mse,common+center);let pe=[],sign=[],pg=[];for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){const d=a[i].y-a[j].y,e=a[i].eta-a[j].eta;pe.push(Math.abs(d-e));sign.push(!sgn(d)||!sgn(e)?.5:sgn(d)===sgn(e)?1:0);pg.push(Math.abs((expit(a[i].eta)-expit(a[j].eta))-((a[i].high+.5)/(a[i].low+a[i].high+1)-(a[j].high+.5)/(a[j].low+a[j].high+1))));}by.push({plot,signature:env.get(plot).signature,n:a.length,common,center,mse,logloss,pairMAE:pe.length?mean(pe):null,rank:sign.length?mean(sign):null,gap:pg.length?mean(pg):null});}
 const avg=k=>{let a=by.filter(r=>r[k]!==null);if(!a.length)return null;return weighted?mean([...new Set(a.map(r=>r.signature))].map(g=>mean(a.filter(r=>r.signature===g).map(r=>r[k])))):mean(a.map(r=>r[k]));};
 return {plots:f.length,groups:gs.length,rows:rows.length,common:avg("common"),center:avg("center"),mse:avg("mse"),logloss:avg("logloss"),pairMAE:avg("pairMAE"),rank:avg("rank"),gap:avg("gap"),by};
 }
 const results={};const modelLedger={};const replay=[];
 for(const cutoff of [5,10]){
 const starts=pred.filter(r=>r.forest==="Apennines"&&r.split==="forest"&&+r.cutoff===cutoff&&r.model==="all"&&+r.rank_moth+ +r.rank_fly>0).sort((a,b)=>a.species.localeCompare(b.species));
 if(starts.length!==3)throw Error("roster "+starts.length);const wt=starts.map(r=>[+r.rank_moth,+r.rank_fly].map(v=>v/(+r.rank_moth+ +r.rank_fly))),wmean=[0,1].map(k=>mean(wt.map(w=>w[k])));
 const sp=starts.map((r,i)=>({species:r.species,eta:logit(+r.pred_upper),w:wt[i]}));
 const all=[];for(const plot of plots)for(const s of sp){let low=count.get(plot+"|"+s.species+"|ground"),high=count.get(plot+"|"+s.species+"|canopy");if(!Number.isFinite(low)||!Number.isFinite(high))throw Error("missing count");if(low+high>0)all.push({plot,species:s.species,low,high,y:Math.log((high+.5)/(low+.5)),base:s.eta,w:s.w});}
 for(const beta of [.5,1]){
 const fixedNames=["frozen","forest_prey","plot_prey","plot_common_diet","forest_common_diet"];
 const expanded=r=>({...r,eta:r.base});
 function update(r,scenario){let a=scenario.startsWith("forest")?pooled:env.get(r.plot).r;return scenario==="frozen"?0:beta*dot(a,scenario.endsWith("common_diet")?wmean:r.w);}
 for(const name of fixedNames){
 let rows=all.map(r=>({...r,eta:r.base+update(r,name)}));let s=score(rows,false),old=oldScore.find(r=>+r.cutoff===cutoff&&+r.beta===beta&&r.scenario===name);if(!old)throw Error("missing archived score");
 check(s.logloss,+old.logloss);check(s.gap,+old.gap_mae);check(s.rows,+old.positive_cells);check(s.plots,+old.plots);
 const m=new Map(rows.map(r=>[r.plot+"|"+r.species,r]));
 let n=0;for(const t of oldPair.filter(r=>+r.cutoff===cutoff&&+r.beta===beta&&r.scenario===name)){const a=m.get(t.plot+"|"+t.species_a),b=m.get(t.plot+"|"+t.species_b);if(!a||!b)throw Error("old pair");check(expit(a.eta)-expit(b.eta),+t.pred_gap);check(expit(a.y)-expit(b.y),+t.obs_gap);n++;}
 replay.push({cutoff,beta,name,logloss:s.logloss,pair_gap_mae:s.gap,pairs:n});}
 for(const local of [1,5,10]){
 const candidates=all.filter(r=>r.low+r.high>=local),num=new Map();for(const r of candidates)num.set(r.plot,(num.get(r.plot)||0)+1);const rows=candidates.filter(r=>num.get(r.plot)>=2);const f=[...new Set(rows.map(r=>r.plot))];if(!f.length){results[[cutoff,beta,local].join("|")]={status:"support_stop"};continue;}
 const scenario={};for(const name of fixedNames){scenario[name]=rows.map(r=>({...r,eta:r.base+update(r,name)}));}
 for(const name of ["forest_prey","plot_prey"]){const center=new Map(f.map(p=>[p,mean(rows.filter(r=>r.plot===p).map(r=>update(r,name)))]));scenario[name+"_shift_only"]=rows.map(r=>({...r,eta:r.base+center.get(r.plot)}));scenario[name+"_center_only"]=rows.map(r=>({...r,eta:r.base+update(r,name)-center.get(r.plot)}));}
 const k=[cutoff,beta,local].join("|");modelLedger[k]=Object.entries(scenario).map(([name,a])=>({name,rows:a.map(r=>({plot:r.plot,species:r.species,low:r.low,high:r.high,y:r.y,eta:r.eta,base:r.base}))}));
 results[k]={status:"complete",cutoff,beta,local,plots:f.length,species:[...new Set(rows.map(r=>r.species))],rows:rows.length,signatures:new Set(f.map(p=>env.get(p).signature)).size,metrics:{}};
 for(const weighting of ["plot","signature"]){let scores=Object.fromEntries(Object.entries(scenario).map(([name,a])=>[name,score(a,weighting==="signature")]));
 const diffs={};for(const [base,aug] of [["frozen","forest_prey"],["frozen","plot_prey"],["forest_prey","plot_prey"],["frozen","plot_common_diet"],["plot_common_diet","plot_prey"],["frozen","plot_prey_shift_only"],["frozen","plot_prey_center_only"]]){let a=scores[base],b=scores[aug];diffs[base+"->"+aug]=Object.fromEntries(["common","center","mse","pairMAE","logloss","gap","rank"].map(m=>[m,m==="rank"?b[m]-a[m]:a[m]-b[m]]));}
 check(scores.plot_prey.common,scores.plot_prey_shift_only.common);check(scores.plot_prey.center,scores.plot_prey_center_only.center);check(scores.frozen.center,scores.plot_prey_shift_only.center);check(scores.frozen.common,scores.plot_prey_center_only.common);
 results[k].metrics[weighting]={scores,diffs};}
 }
 }
 }
 return{checks,maxDiff,replay,results,modelLedger};
}
if(require.main===module){const fs=require("fs"),p=process.argv.slice(2),out=p.pop();fs.writeFileSync(out,JSON.stringify(run(p.map(x=>fs.readFileSync(x,"utf8"))),null,2));}
module.exports=run;
