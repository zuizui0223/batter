// node vp8.cjs VP8_INPUT.json > VP8_RESULT.json
function run(input){
const sum=a=>a.reduce((s,v)=>s+v,0),avg=a=>a.length?sum(a)/a.length:null,dot=(a,b)=>sum(a.map((x,i)=>x*b[i])),group=(a,f)=>Object.values(Object.groupBy(a,f)),sg=x=>Math.abs(x)<1e-10?0:Math.sign(x),inv=x=>1/(1+Math.exp(-x)),logit=p=>Math.log(p/(1-p));let checks=0,maxErr=0;
const ok=(x,m)=>{checks++;if(!x)throw Error(m)},near=(x,y,m)=>{let d=Math.abs(x-y);maxErr=Math.max(maxErr,d);ok(Number.isFinite(d)&&d<1e-8,m+" "+d)};
let R=input.roemer;ok(R.length===23&&R.filter(r=>r.p!==null).length===16&&new Set(R.map(r=>r.species)).size===23,"source roster");ok(R.filter(r=>r.p===null).every(r=>r.nFlights===null&&r.group),"group response not duplicated");
const formula=R.map(r=>({species:r.species,ARI_calculated:(r.FA+r.D3)/r.D5,WLI_calculated:1e4*r.mass/(2*(r.FA+r.D3)*r.D5),ARI_printed:r.ARI,WLI_printed:r.WLI}));for(let r of formula){r.ARI_diff=r.ARI_calculated-r.ARI_printed;r.WLI_diff=r.WLI_calculated-r.WLI_printed}
const formulaAudit={maxARI:Math.max(...formula.map(r=>Math.abs(r.ARI_diff))),maxWLI:Math.max(...formula.map(r=>Math.abs(r.WLI_diff))),aboveHalfRounding:formula.filter(r=>Math.abs(r.ARI_diff)>.0050001||Math.abs(r.WLI_diff)>.0050001)};
function solve(A,b){let n=b.length,M=A.map((r,i)=>[...r,b[i]]);for(let i=0;i<n;i++){let j=i;for(let k=i+1;k<n;k++)if(Math.abs(M[k][i])>Math.abs(M[j][i]))j=k;[M[i],M[j]]=[M[j],M[i]];ok(Math.abs(M[i][i])>1e-12,"singular");let v=M[i][i];M[i]=M[i].map(x=>x/v);for(let j=0;j<n;j++)if(j!==i){let z=M[j][i];M[j]=M[j].map((x,k)=>x-z*M[i][k])}}let c=M.map(r=>r[n]);for(let i=0;i<n;i++)near(dot(A[i],c),b[i],"linear normal eq");return c}
function mastRows(s){let clip=s.clip??.005;return R.filter(r=>r.p!==null&&r.nFlights>=(s.min??0)&&(!s.vesp||r.family==="Vespertilionidae")).map(r=>({...r,y:logit(Math.min(1-clip,Math.max(clip,r.p))),targetP:Math.min(1-clip,Math.max(clip,r.p))}))}
const configs={M:["mass"],MB:["mass","ARI"],MBP:["mass","ARI","PF"],MBB:["mass","ARI","BW"],MBPB:["mass","ARI","PF","BW"],MBW:["mass","ARI","WLI"],MBWP:["mass","ARI","WLI","PF"]};
function fit(tr,keys,lambda){
 const means=keys.map(k=>avg(tr.map(r=>Math.log(r[k])))),sds=keys.map((k,i)=>Math.sqrt(avg(tr.map(r=>(Math.log(r[k])-means[i])**2))));
 const enc=r=>[1,...keys.map((k,i)=>sds[i]>1e-12?(Math.log(r[k])-means[i])/sds[i]:0)],X=tr.map(enc),n=keys.length+1;
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>avg(X.map(r=>r[i]*r[j]))+(i===j&&i>0?lambda:0))),rhs=Array.from({length:n},(_,i)=>avg(X.map((r,j)=>r[i]*tr[j].y))),coef=solve(A,rhs);
 return {keys,means,sds,coef,A,rhs,lambda};
}
function pred(r,f){return dot([1,...f.keys.map((k,i)=>f.sds[i]>1e-12?(Math.log(r[k])-f.means[i])/f.sds[i]:0)],f.coef)}
function metrics(rows){let gs=group(rows,r=>r.genus);return {n:rows.length,genera:gs.length,logitMSE:avg(gs.map(z=>avg(z.map(r=>(r.y-r.pred)**2)))),probMSE:avg(gs.map(z=>avg(z.map(r=>(r.targetP-r.predP)**2)))),byGenus:gs.map(z=>({genus:z[0].genus,n:z.length,logitMSE:avg(z.map(r=>(r.y-r.pred)**2)),probMSE:avg(z.map(r=>(r.targetP-r.predP)**2))}))}}
function internal(s,block){
 let rows=mastRows(s),gs=[...new Set(rows.map(r=>r[block]))],genera=new Set(rows.map(r=>r.genus)).size,folds=gs.map(g=>({hold:g,tr:rows.filter(r=>r[block]!==g),te:rows.filter(r=>r[block]===g)}));
 if(rows.length<10||genera<5||folds.some(f=>f.tr.length<7||new Set(f.tr.map(r=>r.genus)).size<4))return {status:"SUPPORT_STOP",n:rows.length,genera,block,foldSupport:folds.map(x=>({hold:x.hold,n:x.tr.length,genera:new Set(x.tr.map(r=>r.genus)).size}))};
 let fits={},models={};
 for(let [name,keys] of Object.entries(configs)){
 let fs=[],ps=[];for(let f of folds){let v=fit(f.tr,keys,s.lambda??.1);fs.push({hold:f.hold,training:f.tr.map(r=>r.species),fit:v});for(let r of f.te){let yhat=pred(r,v);ps.push({species:r.species,genus:r.genus,family:r.family,hold:f.hold,y:r.y,targetP:r.targetP,pred:yhat,predP:inv(yhat)})}}
 fits[name]=fs;models[name]={metrics:metrics(ps),rows:ps};
 }
 let contrasts={};for(let [a,b] of [["M","MB"],["MB","MBP"],["MB","MBB"],["MB","MBPB"],["MBW","MBWP"]]){
 let x=models[a].metrics,y=models[b].metrics,g=x.byGenus.map(r=>({genus:r.genus,gain:r.logitMSE-y.byGenus.find(z=>z.genus===r.genus).logitMSE}));contrasts[a+"_to_"+b]={logitGain:x.logitMSE-y.logitMSE,relative:1-y.logitMSE/x.logitMSE,probRelative:1-y.probMSE/x.probMSE,positive:g.filter(r=>r.gain>1e-10).length,minDelete:Math.min(...g.map(r=>avg(g.filter(z=>z.genus!==r.genus).map(z=>z.gain)))),byGenus:g,coefficientSigns:Object.fromEntries(configs[b].filter(k=>!configs[a].includes(k)).map(k=>[k,fits[b].map(f=>sg(f.fit.coef[f.fit.keys.indexOf(k)+1]))]))};
 }
 return {status:"EXECUTED",block,n:rows.length,genera,roster:rows.map(r=>r.species),models,fits,contrasts};
}
const settings=[{name:"primary"},{name:"clip01",clip:.01},{name:"clip02",clip:.02},{name:"ridge025",lambda:.025},{name:"ridge4",lambda:.4},{name:"n100",min:100},{name:"vesp",vesp:true}];
const arms=settings.map(s=>({setting:s,genus:internal(s,"genus"),family:s.name==="primary"?internal(s,"family"):null}));
const traitMap=new Map(R.map(r=>[r.species,r]));
function forest(name,s){let E=name==="Germany",h=s.h??.5,src=E?input.E:input.T;return src.flatMap(r=>{let sp=input.alias[r.species]?.accepted??r.species,total=sum(r.counts),u=r.counts.at(-1),l=E&&s.full?sum(r.counts.slice(0,-1)):r.counts[0];if(total<(E?10:s.tCut??10)||(E&&(!r.spaced||u+l<5)))return [];let t=E?traitMap.get(sp):r.traits.find(z=>Number.isFinite(z.f?.mass)&&Number.isFinite(z.f?.PF)&&Number.isFinite(z.f?.AR))?.f;if(!t)return [];let mass=E?t.mass:Math.exp(t.mass),PF=E?t.PF:Math.exp(t.PF);return [{species:sp,originalSpecies:r.species,genus:sp.split("_")[0],mass,PF,counts:r.counts,upper:u,lower:l,y:Math.log((u+h)/(l+h*(E&&s.full?4:1)))}]})}
function ranks(rows,k,dir=1){let a=rows.map(r=>r[k]*dir);return a.map(x=>(a.filter(y=>y<x).length+(a.filter(y=>y===x).length-1)*.5)/(a.length-1))}
function rankPanel(rows){let m=ranks(rows,"mass"),p=ranks(rows,"PF",-1);return rows.map((r,i)=>({...r,rM:m[i],rP:p[i]}))}
function correlation(a,b){let x=a.map(v=>v-avg(a)),y=b.map(v=>v-avg(b));return dot(x,y)/Math.sqrt(dot(x,x)*dot(y,y))}
function decouple(rr){let r=rankPanel(rr),op=[];for(let i=0;i<r.length;i++)for(let j=i+1;j<r.length;j++){let m=sg(r[i].rM-r[j].rM),p=sg(r[i].rP-r[j].rP),y=sg(r[i].y-r[j].y);if(m*p===-1)op.push({a:r[i].species,b:r[j].species,m,p,y,match:y===0?"tie":y===p?"PF":"mass"})}return {n:r.length,rho:correlation(r.map(x=>x.rM),r.map(x=>x.rP)),opposing:op.length,PF:op.filter(x=>x.match==="PF").length,mass:op.filter(x=>x.match==="mass").length,tie:op.filter(x=>x.match==="tie").length,pairs:op}}
function pairRows(r,keys){let a=[];for(let i=0;i<r.length;i++)for(let j=i+1;j<r.length;j++)a.push({i,j,a:r[i].species,b:r[j].species,ga:r[i].genus,gb:r[j].genus,x:keys.map(k=>r[i][k]-r[j][k]),y:r[i].y-r[j].y});return a}
function transfer(tr0,te0,exclusion){
 let excluded=new Set(te0.map(r=>r[exclusion])),tr=tr0.filter(r=>!excluded.has(r[exclusion])),te=te0,ng=a=>new Set(a.map(r=>r.genus)).size;
 let support={train:tr.length,test:te.length,trainGenera:ng(tr),testGenera:ng(te),excluded:tr0.filter(r=>excluded.has(r[exclusion])).map(r=>r.species),trainNames:tr.map(r=>r.species),testNames:te.map(r=>r.species)};
 if(tr.length<6||ng(tr)<4||te.length<4||ng(te)<3)return {status:"SUPPORT_STOP",...support};
 ok(tr.every(r=>!excluded.has(r[exclusion])),"transfer exclusion");
 tr=rankPanel(tr);te=rankPanel(te);let models={};
 for(let [name,keys] of [["M",["rM"]],["MP",["rM","rP"]]]){let t=pairRows(tr,keys),p=pairRows(te,keys),A=keys.map((_,i)=>keys.map((_,j)=>avg(t.map(r=>r.x[i]*r.x[j]))+(i===j?.1:0))),B=keys.map((_,i)=>avg(t.map(r=>r.x[i]*r.y))),beta=solve(A,B),rows=p.map(r=>({...r,pred:dot(r.x,beta)}));models[name]={keys,beta,A,B,rows,mse:avg(rows.map(r=>(r.y-r.pred)**2)),zero:avg(rows.map(r=>r.y*r.y))}}
 let x=models.M,y=models.MP,gain=(a,b)=>avg(a.map(r=>(r.y-r.pred)**2))-avg(b.map(r=>(r.y-r.pred)**2)),loo=[...new Set(te.map(r=>r.genus))].map(g=>({genus:g,gain:gain(x.rows.filter(r=>r.ga!==g&&r.gb!==g),y.rows.filter(r=>r.ga!==g&&r.gb!==g))}));
 return {status:"EXECUTED",...support,models,gain:x.mse-y.mse,relative:1-y.mse/x.mse,loo};
}
const ts=[{name:"primary"},{name:"clip01",clip:.01},{name:"clip02",clip:.02},{name:"h025",h:.25},{name:"h1",h:1},{name:"forestLower",full:true},{name:"t100",tCut:100}];
const cross=ts.map(s=>{let mast=mastRows(s),E=forest("Germany",s),T=forest("Guiana",s),panels={Mast:mast,Germany:E,Guiana:T},comparisons={};for(let n of ["Germany","Guiana"]){comparisons["Mast_to_"+n]={genus:transfer(mast,panels[n],"genus"),species:transfer(mast,panels[n],"species")};comparisons[n+"_to_Mast"]={genus:transfer(panels[n],mast,"genus"),species:transfer(panels[n],mast,"species")}}
 return {setting:s,panels,decoupling:Object.fromEntries(Object.entries(panels).map(([k,r])=>[k,decouple(r)])),comparisons}});
return {formula,formulaAudit,checks,maxErr,arms,cross};
}
if(require.main===module){const fs=require('node:fs');console.log(JSON.stringify(run(JSON.parse(fs.readFileSync(process.argv[2],'utf8')))))}module.exports=run;
