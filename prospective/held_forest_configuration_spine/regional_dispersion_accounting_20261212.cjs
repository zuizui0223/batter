// G15b: same-pair symmetric dispersion accounting, not new field data.
const {execFileSync}=require('child_process');
const ref="2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645",path="prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv";
const run=function run(src){
const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,group=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
const reg={Amana:"A",BDFFP:"A",Caparu:"A",Catuaba:"A",Madre_Selva:"A",Mocoa:"A",Paracou:"A",Pinkaiti:"A",Rio_Itaya:"A",RioDoce:"B",Paranapiacaba:"B",SaltoMorato:"B"};
const [h,...ls]=src.trim().split(/\r?\n/).map(l=>l.split(","));const raw=ls.map(l=>{if(l.length!==h.length)throw Error("csv");let r=Object.fromEntries(h.map((k,i)=>[k,l[i]]));for(let k of ["records","high","low","effort_ratio"])r[k]=r[k]===""?NaN:+r[k];r.panel=r.forest+"|"+r.condition;return r});
let checks=0,maxError=0;function check(a,b){let e=Math.abs(a-b);checks++;maxError=Math.max(maxError,e);if(!(e<1e-9))throw Error("identity "+a+" "+b)}
function prep(cut,trans,omit=[]){let rows=raw.filter(r=>reg[r.forest]&&!omit.includes(r.forest)&&r.method==="capture"&&r.records>=cut&&r.tree_match==="True"&&r.effort_ratio>0&&Number.isInteger(r.high)&&Number.isInteger(r.low)&&r.high>=0&&r.low>=0&&r.high+r.low===r.records).map(r=>{let n=trans==="cap30"?Math.min(30,r.records):r.records,c=trans==="quarter"?.25:.5;let y=Math.log((n*r.high/r.records+c)/(n*r.low/r.records+c)/r.effort_ratio);return {...r,y}});let ps=[];for(let [panel,rr] of group(rows,r=>r.panel)){let a=rr.slice().sort((a,b)=>a.species<b.species?-1:a.species>b.species?1:0);if(new Set(a.map(r=>r.species)).size!==a.length)throw Error("dup");for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)ps.push({pair:a[i].species+"|"+a[j].species,forest:a[i].forest,region:reg[a[i].forest],taxa:[a[i].species,a[j].species],gap:a[i].y-a[j].y})}return [...group(ps,r=>r.pair).values()].flatMap(rr=>[...group(rr,r=>r.forest)].map(([forest,v])=>({...v[0],gap:mean(v.map(r=>r.gap))})))}
function evaluate(rows,df=null,dt=null){
 let vals=[];for(let [pair,rr] of group(rows.filter(r=>r.forest!==df&&!r.taxa.includes(dt)),r=>r.pair)){let a=rr.filter(r=>r.region==="A"),b=rr.filter(r=>r.region==="B");if(a.length<2||b.length<2)continue;
 let x=a.map(r=>r.gap),y=b.map(r=>r.gap),ma=mean(x),mb=mean(y);
 const within=z=>z.flatMap((v,i)=>z.slice(i+1).map(w=>v-w)),cross=x.flatMap(v=>y.map(w=>v-w));
 let da=within(x),db=within(y),wa=mean(da.map(v=>v*v)),wb=mean(db.map(v=>v*v)),c=mean(cross.map(v=>v*v)),ava=sum(x.map(v=>(v-ma)**2))/(x.length-1),avb=sum(y.map(v=>(v-mb)**2))/(y.length-1);
 let excess=c-(wa+wb)/2,centroid=(ma-mb)**2,correction=ava/x.length+avb/y.length;
 check(excess,centroid-correction);check(wa,2*ava);check(wb,2*avb);
 let absA=mean(da.map(Math.abs)),absB=mean(db.map(Math.abs)),absC=mean(cross.map(Math.abs));
 vals.push({pair,taxa:rr[0].taxa,nA:x.length,nB:y.length,forests:rr.map(r=>r.forest),wa,wb,c,excess,centroid,correction,absA,absB,absC,absGainA:absC-absA,absGainB:absC-absB,meanA:ma,meanB:mb});
 }
 if(!vals.length)return {pairs:0,taxa:0,forests:0};
 let keys=["wa","wb","c","excess","centroid","correction","absA","absB","absC","absGainA","absGainB"];
 let stats=Object.fromEntries(keys.map(k=>[k,mean(vals.map(v=>v[k]))]));return {pairs:vals.length,taxa:new Set(vals.flatMap(v=>v.taxa)).size,forests:new Set(vals.flatMap(v=>v.forests)).size,forestsA:new Set(vals.flatMap(v=>v.forests).filter(f=>reg[f]==="A")).size,forestsB:new Set(vals.flatMap(v=>v.forests).filter(f=>reg[f]==="B")).size,...stats,positive_excess:vals.filter(v=>v.excess>0).length,positive_A:vals.filter(v=>v.absGainA>0).length,positive_B:vals.filter(v=>v.absGainB>0).length,vals};
}
let arms={};for(let [id,cut,t,omit] of [["primary",5,"cap30",[]],["strict",10,"cap30",[]],["uncapped",5,"uncapped",[]],["quarter",5,"quarter",[]],["omit",5,"cap30",["Amana","Catuaba","Pinkaiti","Paracou"]]]){let rows=prep(cut,t,omit),v=evaluate(rows),delf=[...new Set(rows.map(r=>r.forest))].map(f=>{let z=evaluate(rows,f);let {vals,...rest}=z;return {deleted:f,...rest}}),delt=[...new Set(rows.flatMap(r=>r.taxa))].map(t=>{let z=evaluate(rows,null,t);let {vals,...rest}=z;return {deleted:t,...rest}});let {vals,...rest}=v;arms[id]={...rest,forest_deletion:delf,taxon_deletion:delt,vals:id==="primary"?vals:undefined}}
return {checks,maxError,arms};
};
console.log(JSON.stringify({source:{ref,path},...run(execFileSync('git',['show',ref+':'+path],{encoding:'utf8',maxBuffer:4194304}))},null,2));
