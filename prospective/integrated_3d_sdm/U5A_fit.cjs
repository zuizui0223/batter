// node prospective/integrated_3d_sdm/U5A_fit.cjs from repo root
const fs=require('fs'),crypto=require('crypto');
const pins={
  "south": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/southern_tables.csv",
    "2bea0e78993fc2fefaf269cb7d14d02663ec6e2f"
  ],
  "salto": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_captures.csv",
    "a95e516c7bb4d636f90badce91aab150e71ffb05"
  ],
  "san": [
    "prospective/integrated_3d_sdm/U4A_san_rafael_counts.csv",
    "3ca2e6239f9cc21ccb23c3781c12c024090b729c"
  ],
  "old": [
    "prospective/integrated_3d_sdm/U4A_RESULT.json",
    "2fbba4ac26b5d74a17c140b503009a425465d29c"
  ]
};
let raw={};for(const [k,[p,h]] of Object.entries(pins)){const b=fs.readFileSync(p);const got=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(got!==h)throw Error('pin '+k);raw[k]=b.toString('utf8');}
function run(raw){
const sum=a=>a.reduce((s,x)=>s+x,0),dot=(a,b)=>sum(a.map((x,i)=>x*b[i])),mean=a=>sum(a)/a.length;
const parse=s=>{const [head,...rows]=s.trim().split(/\r?\n/);const h=head.split(",");return rows.map(r=>{let a=r.split(",");if(a.length!==h.length)throw Error("width");return Object.fromEntries(h.map((k,i)=>[k,a[i]]))})};
let train=[];const pBands=[[0,3],[4,7],[8,12]],sBands=[[0,3],[4,8]],sanBands={methods:[[.5,3],[3,5.5],[5.5,8],[8,10.5]],table4:[[0,2.5],[2.5,5],[5,7.5],[7.5,10]]};
const south=parse(raw.south).filter(r=>r.forest==="Paranapiacaba"),salto=parse(raw.salto),san=parse(raw.san);
if(south.length!==14||salto.length!==25||san.length!==29)throw Error("rows");
function panel(f,s,y,bands){if(y.some(x=>x<0||!Number.isInteger(x)))throw Error("counts");return {f,s,y,n:sum(y),bands}}
for(const r of south){if(+r.effort_ratio!==1)throw Error("effort");train.push(panel("Paranapiacaba",r.species,[+r.low,+r.middle,+r.high],pBands))}
for(const r of salto){if(+r.effort_m2h_per_layer!==52020)throw Error("effort");train.push(panel("SaltoMorato",r.species,[+r.low,+r.middle],sBands))}
const target=san.map(r=>{let a=panel("SanRafael",r.source_label.toLowerCase().trim().replace(/\s+/g,"_"),["A","B","C","D"].map(k=>+r[k]),sanBands.methods);if(a.n!==+r.table3_total)throw Error("target row");return a});
if(sum(target.map(r=>r.n))!==448||sum(south.map(r=>+r.low))!==64||sum(south.map(r=>+r.middle))!==30||sum(south.map(r=>+r.high))!==23||sum(salto.map(r=>+r.low))!==473||sum(salto.map(r=>+r.middle))!==437||sum(salto.map(r=>+r.high))!==290)throw Error("source margin");
if(new Set(train.map(r=>r.f+"|"+r.s)).size!==train.length)throw Error("duplicate");
const old=JSON.parse(raw.old),models=["Z","L","Q","S"];
const audit={fits:0,gradient_max:0,finite_difference_max:0,mass_closure:0,refinement_max:0,coarse_mass_identity:0};
const gn=[-Math.sqrt(3/5),0,Math.sqrt(3/5)],gw=[5/9,8/9,5/9];
function dims(m,known){return m==="Z"?0:m==="L"?1:m==="Q"?2:2+known.length}
function xvec(m,z,s,known){let t=(z-6)/6;if(m==="Z")return [];if(m==="L")return [t];let a=[t,t*t];if(m==="S")a.push(...known.map(k=>k===s?t:0));return a}
function nodes(m,band,s,known,refine=1){
let [lo,hi]=band;let a=[];for(let j=0;j<refine;j++){let l=lo+(hi-lo)*j/refine,h=lo+(hi-lo)*(j+1)/refine;for(let i=0;i<3;i++)a.push({x:xvec(m,(l+h)/2+(h-l)/2*gn[i],s,known),w:gw[i]/(2*refine)})}return a;
}
function evalNodes(nodes,b){let scores=nodes.map(n=>dot(n.x,b)+Math.log(n.w)),mx=Math.max(...scores),exp=scores.map(v=>Math.exp(v-mx)),s=sum(exp);return {log:mx+Math.log(s),g:b.map((_,i)=>sum(nodes.map((n,j)=>exp[j]*n.x[i]))/s)}}
function prob(levels,b,eff){const a=levels.map(n=>evalNodes(n,b)),v=a.map((n,j)=>n.log+Math.log(eff[j])),mx=Math.max(...v),e=v.map(z=>Math.exp(z-mx)),p=e.map(z=>z/sum(e));audit.mass_closure=Math.max(audit.mass_closure,Math.abs(sum(p)-1));return {p,g:a.map(z=>z.g)}}
function fit(rows,m,pen){
let known=m==="S"?[...new Set(rows.map(r=>r.s))].sort():[],d=dims(m,known),fs=[...new Set(rows.map(r=>r.f))];if(!rows.length)throw Error("empty");
let prepared=rows.map(r=>({y:r.y.map(y=>y/r.n),levels:r.bands.map(b=>nodes(m,b,r.s,known)),w:1/fs.length/rows.filter(z=>z.f===r.f).length}));
function obj(b){let v=pen*dot(b,b)/2,g=b.map(x=>pen*x);for(let r of prepared){let a=prob(r.levels,b,r.y.map(()=>1));v-=r.w*sum(r.y.map((y,k)=>y?y*Math.log(a.p[k]):0));for(let k=0;k<r.y.length;k++)for(let j=0;j<d;j++)g[j]+=r.w*(a.p[k]-r.y[k])*a.g[k][j]}return {v,g}}
if(!d)return {m,known,b:[],obj:obj([]).v};
let x=Array(d).fill(0),a=obj(x),B=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?1:0));
let test=x.map((_,i)=>(i%3-1)*.07),tg=obj(test).g;for(let i=0;i<d;i++){let l=test.slice(),h=test.slice();l[i]-=1e-5;h[i]+=1e-5;audit.finite_difference_max=Math.max(audit.finite_difference_max,Math.abs((obj(h).v-obj(l).v)/2e-5-tg[i]));}
let it=0;
for(;it<500;it++){if(Math.max(...a.g.map(Math.abs))<1e-8)break;let dir=B.map(row=>-dot(row,a.g));if(dot(dir,a.g)>=0){dir=a.g.map(g=>-g);B=Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>i===j?1:0))}
let step=1,b,bx;for(let ls=0;ls<50;ls++){bx=x.map((v,i)=>v+step*dir[i]);b=obj(bx);if(b.v<=a.v+1e-4*step*dot(a.g,dir))break;step*=.5;}
let s=bx.map((v,i)=>v-x[i]),y=b.g.map((g,i)=>g-a.g[i]),ys=dot(y,s);if(ys>1e-14){let By=B.map(row=>dot(row,y)),yBy=dot(y,By);B=B.map((row,i)=>row.map((v,j)=>v+(ys+yBy)*s[i]*s[j]/(ys*ys)-(By[i]*s[j]+s[i]*By[j])/ys));}
x=bx;a=b;
}
let grad=Math.max(...a.g.map(Math.abs));audit.gradient_max=Math.max(audit.gradient_max,grad);audit.fits++;if(grad>2e-7||!Number.isFinite(a.v))throw Error("fit "+m+" "+grad);return {m,known,b:x,obj:a.v,gradient:grad,it};
}
function predict(r,fit,bands=r.bands,mult=1){const eff=bands.map((_,i)=>i>=2?mult:1),a=prob(bands.map(b=>nodes(fit.m,b,r.s,fit.known)),fit.b,eff).p,b=prob(bands.map(b=>nodes(fit.m,b,r.s,fit.known,32)),fit.b,eff).p;audit.refinement_max=Math.max(audit.refinement_max,...a.map((v,i)=>Math.abs(v-b[i])));const y=r.y.map(y=>y/r.n);return {p:a,ce:-sum(y.map((y,i)=>y?y*Math.log(a[i]):0)),tv:sum(y.map((y,i)=>Math.abs(y-a[i])))/2}}
function evaluate(rs,fits,bands=null,mult=1,known){const detail=rs.map(r=>({species:r.s,forest:r.f,n:r.n,donor_known:known.includes(r.s),observed:r.y.map(y=>y/r.n),models:Object.fromEntries(fits.map(f=>[f.m,predict(r,f,bands||r.bands,mult)]))}));return detail}
function metric(rows){if(!rows.length)return null;return {panels:rows.length,captures:sum(rows.map(r=>r.n)),scores:Object.fromEntries(models.map(m=>[m,{CE:mean(rows.map(r=>r.models[m].ce)),TV:mean(rows.map(r=>r.models[m].tv)),count_CE:sum(rows.map(r=>r.n*r.models[m].ce))/sum(rows.map(r=>r.n))}]))}}
const fitsOut=[],held=[],ext=[],supports=[];
for(let cut of [1,5,10]){
let tr=train.filter(r=>r.n>=cut),te=target.filter(r=>r.n>=cut),known=[...new Set(tr.map(r=>r.s))].sort(),oldRoster=old.rosters.find(r=>r.cut===cut).labels;
supports.push({cut,training:tr.map(r=>({forest:r.f,species:r.s,counts:r.y,n:r.n})),training_taxa:known,training_by_forest:[...new Set(tr.map(r=>r.f))].map(f=>({forest:f,panels:tr.filter(r=>r.f===f).length,captures:sum(tr.filter(r=>r.f===f).map(r=>r.n))})),target:te.length,target_captures:sum(te.map(r=>r.n)),target_known:te.filter(r=>known.includes(r.s)).map(r=>r.s),target_old_MD1:te.filter(r=>oldRoster.includes(r.s)).map(r=>r.s)});
for(let penalty of cut===5?[.025,.05,.1]:[.05]){
let f=models.map(m=>fit(tr,m,penalty));fitsOut.push({cut,penalty,fits:f});
for(let forest of ["Paranapiacaba","SaltoMorato"]){let a=tr.filter(r=>r.f!==forest),b=tr.filter(r=>r.f===forest),f2=models.map(m=>fit(a,m,penalty)),k=[...new Set(a.map(r=>r.s))];let d=evaluate(b,f2,null,1,k);held.push({cut,penalty,forest,metrics:metric(d),known_metrics:metric(d.filter(r=>r.donor_known)),novel_metrics:metric(d.filter(r=>!r.donor_known)),details:d})}
for(let [geometry,bands] of Object.entries(sanBands))for(let mult of [.5,1,2]){
let d=evaluate(te,f,bands,mult,known),oldD=old.scenarios.find(r=>r.cut===cut&&r.geo===geometry&&r.upper_effort_multiplier===mult);let common=d.filter(r=>oldRoster.includes(r.species));const oldSubset=oldD.metrics;ext.push({cut,penalty,geometry,upper_effort_multiplier:mult,all:metric(d),known:metric(d.filter(r=>r.donor_known)),novel:metric(d.filter(r=>!r.donor_known)),old_MD1_roster:metric(common),old_MD1_metrics:oldSubset,details:d});
}
}
}
// Coarse factorization mass identity on arbitrary m with normalized lower conditional; no biological estimates.
const primary=fitsOut.find(r=>r.cut===5&&r.penalty===.05);for(const f of primary.fits){let q=prob([[0,3],[3,6],[6,9],[9,12]].map(b=>nodes(f.m,b,"carollia_perspicillata",f.known)),f.b,[1,1,1,1]).p;for(let m of [0,.2,.5,.8,1])audit.coarse_mass_identity=Math.max(audit.coarse_mass_identity,Math.abs(sum(q.map(v=>m*v))-m),Math.abs(sum(q.map(v=>m*v))+1-m-1));}
return {status:"EXPLORATORY_COARSE_FINE_DIAGNOSTIC_NO_PROMOTION",supports,fits:fitsOut,held,external:ext,audit,notes:"Training two lower-domain forests only; San Rafael outcomes already known from U4A, not independent hypothesis confirmation. Coarse mass is unchanged by construction; not tested. No actual use or detection calibration."};
}
console.log(JSON.stringify(run(raw),null,2));
