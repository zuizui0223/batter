// G15 regional contrast transfer; fixed archive, not causal or new field data.
const {execFileSync}=require('child_process');
const ref="2ce88d9f2ecdc7aa8c2c67c782f70e74e6a92645",path="prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv";
const run=function run(src){
 const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,group=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 const broad={Amana:"Amazon-Guiana",BDFFP:"Amazon-Guiana",Caparu:"Amazon-Guiana",Catuaba:"Amazon-Guiana",Madre_Selva:"Amazon-Guiana",Mocoa:"Amazon-Guiana",Paracou:"Amazon-Guiana",Pinkaiti:"Amazon-Guiana",Rio_Itaya:"Amazon-Guiana",RioDoce:"Atlantic",Paranapiacaba:"Atlantic",SaltoMorato:"Atlantic",Dzibilchaltun:"Yucatan",Guacharacal:"Colombia-dry",Makiling:"Luzon",Palanan:"Luzon",Aargau:"Europe",Apennines:"Europe",Bavarian:"Europe",Belarus_E1:"Europe",Thayatal:"Europe",Greensboro:"North-America",Nouragues:"Amazon-Guiana"};
 const fine={...broad,Amana:"Amazon-central/east",BDFFP:"Amazon-central/east",Pinkaiti:"Amazon-central/east",Caparu:"Amazon-west",Catuaba:"Amazon-west",Madre_Selva:"Amazon-west",Mocoa:"Amazon-west",Rio_Itaya:"Amazon-west",Paracou:"Guiana",Nouragues:"Guiana"};
 const country={Amana:"Brazil",BDFFP:"Brazil",Caparu:"Colombia",Catuaba:"Brazil",Madre_Selva:"Peru",Mocoa:"Colombia",Paracou:"French Guiana",Pinkaiti:"Brazil",Rio_Itaya:"Peru",RioDoce:"Brazil",Paranapiacaba:"Brazil",SaltoMorato:"Brazil",Dzibilchaltun:"Mexico",Guacharacal:"Colombia",Makiling:"Philippines",Palanan:"Philippines",Aargau:"Switzerland",Apennines:"Italy",Bavarian:"Germany",Belarus_E1:"Belarus",Thayatal:"Austria",Greensboro:"USA",Nouragues:"French Guiana"};
 let checks=0,maxError=0;function check(a,b,tol=1e-9){let e=Math.abs(a-b);checks++;maxError=Math.max(maxError,e);if(!(e<tol))throw Error("numeric check "+a+" "+b)}
 const [h,...ls]=src.trim().split(/\r?\n/).map(l=>l.split(","));const raw=ls.map(l=>{if(l.length!==h.length)throw Error("csv");let r=Object.fromEntries(h.map((k,i)=>[k,l[i]]));for(let k of ["records","high","low","effort_ratio"])r[k]=r[k]===""?NaN:+r[k];r.panel=r.forest+"|"+r.condition;return r});check(raw.length,594);
 const fields=["ae","se","order","mean_ae","mean_se","mean_order"];
 const avgObj=xs=>Object.fromEntries(fields.map(k=>[k,mean(xs.map(x=>x[k]))]));
 const rank=(a,b)=>Math.abs(a)<1e-10||Math.abs(b)<1e-10?.5:+(a*b>0);
 function prep(method,cut,trans,exclude=[]){
 let rows=raw.filter(r=>r.method===method&&r.records>=cut&&r.tree_match==="True"&&r.effort_ratio>0&&Number.isInteger(r.high)&&Number.isInteger(r.low)&&r.high>=0&&r.low>=0&&r.high+r.low===r.records&&r.forest!=="PedrasGrandes"&&!exclude.includes(r.forest)).map(r=>{let n=trans==="cap30"?Math.min(30,r.records):r.records,c=trans==="quarter"?.25:.5;let y=Math.log((n*r.high/r.records+c)/(n*r.low/r.records+c)/r.effort_ratio);return {...r,y,uncorrected:y+Math.log(r.effort_ratio)}});let pg=group(rows,r=>r.panel);rows=rows.filter(r=>pg.get(r.panel).length>=2);
 let pairs=[];for(let [panel,rr] of group(rows,r=>r.panel)){let a=rr.slice().sort((a,b)=>a.species<b.species?-1:a.species>b.species?1:0);if(new Set(a.map(r=>r.species)).size!==a.length)throw Error("duplicate species");for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){let u=a[i],v=a[j];check(u.y-v.y,u.uncorrected-v.uncorrected);pairs.push({panel,forest:u.forest,pair:u.species+"|"+v.species,taxa:[u.species,v.species],gap:u.y-v.y})}}
 return {rows:rows.length,pairs,forests:[...new Set(rows.map(r=>r.forest))]};
 }
 function evaluate(pairs,regions,remove=[]){
 let p=pairs.filter(r=>!remove.includes(r.forest)),index=new Map;for(let [pair,rs] of group(p,r=>r.pair))index.set(pair,new Map([...group(rs,r=>r.forest)].map(([f,v])=>[f,mean(v.map(r=>r.gap))])));
 let scored=[];
 for(let r of p){let own=[],other=[];for(let [f,gap] of index.get(r.pair)){if(f===r.forest)continue;if(!regions[f]||!regions[r.forest])throw Error("region");(regions[f]===regions[r.forest]?own:other).push({f,gap})}if(!own.length||!other.length)continue;
 function score(a){let g=mean(a.map(x=>x.gap));return {ae:mean(a.map(x=>Math.abs(x.gap-r.gap))),se:mean(a.map(x=>(x.gap-r.gap)**2)),order:mean(a.map(x=>rank(x.gap,r.gap))),mean_ae:Math.abs(g-r.gap),mean_se:(g-r.gap)**2,mean_order:rank(g,r.gap)}}
 let a=score(own),b=score(other);scored.push({...r,region:regions[r.forest],inside:own.length,outside:other.length,own:a,other:b,donors_in:own.map(x=>x.f),donors_out:other.map(x=>x.f)});
 }
 if(!scored.length)return {forests:0,taxa:0,regions:0,pair_panels:0};
 let forestRows=[];for(let [f,rs] of group(scored,r=>r.forest)){let pp=[...group(rs,r=>r.panel).values()];let own=avgObj(pp.map(v=>avgObj(v.map(x=>x.own)))),other=avgObj(pp.map(v=>avgObj(v.map(x=>x.other))));forestRows.push({forest:f,region:regions[f],pair_panels:rs.length,own,other,gain:other.ae-own.ae})}
 let own=avgObj(forestRows.map(r=>r.own)),other=avgObj(forestRows.map(r=>r.other)),regionRows=[...group(forestRows,r=>r.region)].map(([region,rr])=>({region,forests:rr.length,own:avgObj(rr.map(r=>r.own)),other:avgObj(rr.map(r=>r.other)),gain:mean(rr.map(r=>r.gain))}));
 let gain=other.ae-own.ae;check(gain,mean(forestRows.map(r=>r.gain)));
 return {forests:forestRows.length,taxa:new Set(scored.flatMap(r=>r.taxa)).size,regions:regionRows.length,pair_panels:scored.length,distinct_pairs:new Set(scored.map(r=>r.pair)).size,own,other,gain,relative_gain:gain/other.ae,wins:forestRows.filter(r=>r.gain>1e-12).length,target_delete_min:forestRows.length>1?Math.min(...forestRows.map((_,i)=>mean(forestRows.filter((_,j)=>i!==j).map(r=>r.gain)))):null,region_equal_gain:mean(regionRows.map(r=>r.gain)),avg_inside_donors:mean(scored.map(r=>r.inside)),avg_outside_donors:mean(scored.map(r=>r.outside)),forestRows,regionRows,scored};
 }
 let arms={};for(let a of [{id:"capture5_broad",method:"capture",cut:5,trans:"cap30",regions:broad},{id:"capture10_broad",method:"capture",cut:10,trans:"cap30",regions:broad},{id:"capture5_uncapped",method:"capture",cut:5,trans:"uncapped",regions:broad},{id:"capture5_quarter",method:"capture",cut:5,trans:"quarter",regions:broad},{id:"capture5_source_omission",method:"capture",cut:5,trans:"cap30",regions:broad,exclude:["Amana","Catuaba","Pinkaiti","Paracou"]},{id:"capture5_fine",method:"capture",cut:5,trans:"cap30",regions:fine},{id:"capture5_country",method:"capture",cut:5,trans:"cap30",regions:country},{id:"acoustic5_broad",method:"acoustic",cut:5,trans:"cap30",regions:broad},{id:"acoustic10_broad",method:"acoustic",cut:10,trans:"cap30",regions:broad}]){
 let d=prep(a.method,a.cut,a.trans,a.exclude),e=evaluate(d.pairs,a.regions);let del=d.forests.map(f=>{let v=evaluate(d.pairs,a.regions,[f]);return {forest:f,forests:v.forests,taxa:v.taxa,regions:v.regions,gain:v.gain??null}});let eligible=del.filter(r=>r.forests>=5&&r.taxa>=10&&r.regions>=2);
 let {scored,...rest}=e;arms[a.id]={...rest,archive_rows:d.rows,full_forest_delete:del,min_full_delete_supported:eligible.length?Math.min(...eligible.map(r=>r.gain)):null,full_delete_min_any:del.some(r=>r.gain!==null)?Math.min(...del.filter(r=>r.gain!==null).map(r=>r.gain)):null,support:e.forests>=5&&e.taxa>=10&&e.regions>=2};if(a.id==="capture5_broad")arms[a.id].scored=scored;
 }
 return {checks,maxError,arms,region_maps:{broad,fine,country}};
};
console.log(JSON.stringify({source:{ref,path},...run(execFileSync('git',['show',ref+':'+path],{encoding:'utf8',maxBuffer:4194304}))},null,2));
