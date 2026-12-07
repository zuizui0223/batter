// Run at repository root: node prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/peer_calibrated_shift.mjs
import fs from 'node:fs';
import crypto from 'node:crypto';
const paths=["prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/sdm_forest_inputs.csv","prospective/batter_vertical_db/reversal_v4/results/forest_rank_inputs.csv","prospective/batter_vertical_db/reversal_v4/madre_selva_2012.csv","prospective/batter_vertical_db/reversal_v4/morro_sao_pedro.csv","prospective/el_vertical_niche_turnover/sdm_profile_scale/site_profiles.csv","prospective/el_vertical_niche_turnover/same_strategy_forest/reported_strategy.csv"], blobs=["e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d","b896c98dd12d178db2e20c13fd8c50f629b41c43","060c777d41d29513e6c17a541d49eeda6afedb6c","b39696f21b0bd48de5746eef1e78e7da4ef8932f","5412ca94a5ca1b0729f6876e21715ec46d8a6b8b","9ab6464b0bbaf9e6b20b734037cec374222500b9","c318e7d4c4c4c35285f993d8025943d253427739"];
const data=paths.map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex')!==blobs[i])throw Error('input mismatch '+p);return b.toString('utf8')});
function run(inputs){
const parse=s=>{let [h,...l]=s.trim().split(/\r?\n/),k=h.split(",");return l.map(v=>{let x=v.split(",");if(x.length!==k.length)throw Error("bad width "+v);return Object.fromEntries(x.map((w,i)=>[k[i],w]))})};
const [baseRows,can,ranks,ms,morro,prof,strat]=inputs.map(parse),sum=(a,f=x=>x)=>a.reduce((s,x)=>s+f(x),0),mean=(a,f=x=>x)=>sum(a,f)/a.length,group=(a,key)=>{let m=new Map();for(const x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},norm=x=>x.toLowerCase().replaceAll(" ","_");
const rows=baseRows.filter(x=>x.method==="capture"&&x.low!==""&&x.high!==""&&+x.effort_ratio>0).map(x=>({forest:x.forest,campaign:"v3",condition:x.condition,sp:x.species,l:+x.low,h:+x.high,e:+x.effort_ratio}));
for(const x of ms)rows.push({forest:"Madre_Selva",campaign:"Michuy2012",condition:x.habitat,sp:norm(x.source_species),l:+x.low,h:+x.high,e:1.5});
for(const x of morro)rows.push({forest:"MorroSaoPedro",campaign:"Pires2013",condition:"pooled",sp:norm(x.source_species),l:+x.low_captures-+x.low_recaptures,h:+x.high_captures-+x.high_recaptures,e:1});
const key=x=>[x.forest,x.campaign,x.condition,x.sp].join("|"),map=new Map(rows.map(x=>[key(x),x]));if(map.size!==rows.length)throw Error("duplicate");let checks=0;for(const x of ranks.filter(x=>x.method==="capture"))for(const s of ["a","b"]){let k=key({...x,sp:x[s]}),q=map.get(k);if(!q||q.l!==+x["l"+s]||q.h!==+x["h"+s]||Math.abs(q.e-+x.effort_ratio)>1e-8)throw Error("v4 mismatch "+k);checks++}
const C=new Set(can.map(x=>x.forest)),P=new Set([...group(prof,x=>x.forest)].filter(([f,g])=>g.length===16).map(([f])=>f)),S=new Map(strat.filter(x=>x.split_source==="False").map(x=>[x.species,[x.foraging_stratum,x.dphy_plant,x.dphy_vertebrate,x.dphy_invertebrate].join("|")]));
for(const r of rows){r.n=r.l+r.h;r.strategy=S.get(r.sp)||null;}
const eligible=rows.filter(x=>P.has(x.forest)&&C.has(x.forest)&&/^[a-z]+_[a-z]+$/.test(x.sp)),sigmoid=x=>x>=0?1/(1+Math.exp(-x)):Math.exp(x)/(1+Math.exp(x)),softplus=x=>Math.max(x,0)+Math.log1p(Math.exp(-Math.abs(x))),loss=(y,eta)=>softplus(eta)-y*eta;
const bad=new Set(["BDFFP","PedrasGrandes","Makiling"]),isclean=x=>!bad.has(x.forest)&&!(x.campaign==="Michuy2012"&&x.condition==="floodplain"),panel=x=>x.campaign+"|"+x.condition;
function fitStatic(tr){
 const fw=new Map([...group(tr,x=>x.forest)].map(([f,g])=>[f,100/sum(g,r=>Math.min(r.n,30))]));
 const D=tr.map(r=>({...r,w:Math.min(r.n,30)*fw.get(r.forest),y:r.h/r.n,o:Math.log(r.e)})),G=group(D,x=>x.sp);
 function one(g,mu){let lo=-100,hi=100,theta=mu,der=0;for(let i=0;i<70;i++){let v=.5*(theta-mu),h=.5;for(const r of g){let p=sigmoid(theta+r.o);v+=r.w*(p-r.y);h+=r.w*p*(1-p)}der=.5/h;if(Math.abs(v)<1e-11)break;if(v>0)hi=theta;else lo=theta;let next=theta-v/h;theta=next>lo&&next<hi?next:(lo+hi)/2;}return{theta,der}}
 let mu=0,out,max=Infinity;for(let i=0;i<100;i++){out=new Map([...G].map(([s,g])=>[s,one(g,mu)]));let f=.01*mu+.5*sum([...out.values()],x=>mu-x.theta),h=.01+.5*sum([...out.values()],x=>1-x.der);max=Math.abs(f);if(max<1e-10)break;mu-=Math.max(-5,Math.min(5,f/h))}
 if(max>1e-7)throw Error("static convergence");
 return new Map([...out].map(([s,x])=>[s,x.theta]));
}
function offset(peers,theta,lambda){const sg=group(peers,x=>x.sp),D=[];for(const g of sg.values()){let den=sum(g,r=>Math.min(r.n,30)),sw=Math.min(30,sum(g,r=>r.n));for(const r of g)D.push({w:sw*Math.min(r.n,30)/den,y:r.h/r.n,eta:theta.get(r.sp)+Math.log(r.e)})}
 let d=0;for(let i=0;i<60;i++){let v=lambda*d,h=lambda;for(const r of D){let p=sigmoid(r.eta+d);v+=r.w*(p-r.y);h+=r.w*p*(1-p)}if(Math.abs(v)<1e-10)return d;d-=Math.max(-3,Math.min(3,v/h))}throw Error("offset convergence")
}
const expected={"5|false":.629738574765253,"10|false":.6380025827412864,"5|true":.6501071966278874,"10|true":.6535470166627719};
function test(cut,clean,lambda){
 const D=eligible.filter(r=>r.n>=cut&&(!clean||isclean(r))),fs=[...new Set(D.map(r=>r.forest))].sort(),all=[],records=[],pairs=[],offsets=[];
 for(const f of fs){let tr0=D.filter(x=>x.forest!==f),rep=new Set([...group(tr0,x=>x.sp)].filter(([k,g])=>new Set(g.map(x=>x.forest)).size>=2).map(([k])=>k)),tr=tr0.filter(x=>rep.has(x.sp)),te=D.filter(x=>x.forest===f&&rep.has(x.sp));if(!te.length||new Set(tr.map(x=>x.forest)).size<3)continue;const theta=fitStatic(tr);
 function point(r,d){let eta=theta.get(r.sp)+d,p=sigmoid(eta),obs=(r.h+.5)/(r.h+.5+(r.l+.5)*r.e);return {nll:loss(r.h/r.n,eta+Math.log(r.e)),mae:100*Math.abs(p-obs),p,obs}}
 for(const r of te){all.push({...r,...point(r,0)});const peers=te.filter(x=>x.sp!==r.sp),local=peers.filter(x=>panel(x)===panel(r));if(new Set(local.map(x=>x.sp)).size<3)continue;const dF=offset(peers,theta,lambda),dP=offset(local,theta,lambda);
 for(const [model,d] of [["static",0],["forest_peer",dF],["panel_peer",dP]])records.push({...r,model,delta:d,...point(r,d)});
 offsets.push({forest:f,panel:panel(r),sp:r.sp,dF,dP,peerSpecies:new Set(peers.map(x=>x.sp)).size,localSpecies:new Set(local.map(x=>x.sp)).size});
 }
 for(const g of group(te.filter(x=>x.strategy),x=>panel(x)+"|"+x.strategy).values()){g.sort((a,b)=>a.sp.localeCompare(b.sp));for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){const a=g[i],b=g[j],peers=te.filter(x=>x.sp!==a.sp&&x.sp!==b.sp),local=peers.filter(x=>panel(x)===panel(a));if(new Set(local.map(x=>x.sp)).size<3)continue;
 const xF=offset(peers,theta,lambda),xP=offset(local,theta,lambda);for(const [model,d] of [["static",0],["forest_peer",xF],["panel_peer",xP]]){let pa=point(a,d),pb=point(b,d),o=100*(pa.obs-pb.obs),p=100*(pa.p-pb.p);if(Math.abs((theta.get(a.sp)+d)-(theta.get(b.sp)+d)-(theta.get(a.sp)-theta.get(b.sp)))>1e-10)throw Error("rank invariant");pairs.push({forest:f,key:a.sp+"|"+b.sp,panel:panel(a),model,obs:o,pred:p,mae:Math.abs(o-p)})}}}
 }
 const staticFull=mean([...group(all,x=>x.forest).values()],g=>mean([...group(g,x=>x.sp).values()],v=>mean(v,x=>x.nll)));if(Math.abs(staticFull-expected[cut+"|"+clean])>1e-7)throw Error("static reproduction "+staticFull+" expected "+expected[cut+"|"+clean]);
 let scores=[];for(const [k,g] of group(records,x=>x.forest+"|"+x.model)){let [forest,model]=k.split("|"),s=[...group(g,x=>x.sp).values()];scores.push({forest,model,species:s.length,rows:g.length,nll:mean(s,v=>mean(v,x=>x.nll)),mae:mean(s,v=>mean(v,x=>x.mae))})}
 let ps=[];for(const [k,g] of group(pairs,x=>x.forest+"|"+x.model)){let [forest,model]=k.split("|"),s=[...group(g,x=>x.key).values()];ps.push({forest,model,pairs:s.length,rows:g.length,mae:mean(s,v=>mean(v,x=>x.mae))})}
 let agg=["static","forest_peer","panel_peer"].map(model=>{let g=scores.filter(x=>x.model===model),p=ps.filter(x=>x.model===model);return{model,forests:g.length,nll:mean(g,x=>x.nll),mae:mean(g,x=>x.mae),better_static:g.filter(x=>x.nll<scores.find(y=>y.forest===x.forest&&y.model==="static").nll-1e-12).length,pair_mae:mean(p,x=>x.mae),pair_forests:p.length}})
 return{cut,clean,lambda,staticFull,staticFullRows:all.length,heldRows:records.filter(x=>x.model==="static").length,heldSpecies:new Set(records.map(x=>x.sp)).size,heldPairs:new Set(pairs.map(x=>x.key)).size,aggregate:agg,scores,pairScores:ps,offsets}
}
const result=[];for(const [cut,clean] of [[5,false],[10,false],[5,true],[10,true]])for(const lambda of [2,.5,8])result.push(test(cut,clean,lambda));return{checks,results:result}
}
console.log(JSON.stringify(run(data),null,2));
