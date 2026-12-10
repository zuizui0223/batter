function census(ledgerJSON,fieldCSV,d5JSON,fullJSON){
 const led=JSON.parse(ledgerJSON), d5=JSON.parse(d5JSON).traits, full=JSON.parse(fullJSON).source.roster;
 const uniq=a=>[...new Set(a)], gen=s=>s.split("_")[0], key=(f,c,s)=>[f,c,s].join("|"), panel=(f,c)=>[f,c].join("|"), pair=(a,b)=>[a,b].sort().join("|");
 function csv(s){let rows=[],r=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else v+=c}else if(c==='"')q=true;else if(c===","){r.push(v);v=""}else if(c==="\n"){r.push(v.replace(/\r$/,""));if(r.some(x=>x.trim()))rows.push(r);r=[];v=""}else v+=c}if(v||r.length){r.push(v);if(r.some(x=>x.trim()))rows.push(r)}let h=rows.shift();if(q||rows.some(x=>x.length!==h.length))throw Error("csv mismatch");return rows.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]])))}
 let fields=csv(fieldCSV).filter(x=>x.method==="capture"&&+x.records>=5), fm=new Map;
 for(let x of fields){let k=key(x.forest,x.condition,x.species);if(!fm.has(k))fm.set(k,[]);fm.get(k).push(x)}
 const selected=led.filter(x=>(x.settings.roster==="fixed"&&x.settings.mode==="full"&&x.settings.source==="combined_clean"&&x.settings.geo==="outside")||(x.settings.roster==="fruit"&&x.settings.mode==="D5"&&((x.settings.source==="combined_clean"&&x.settings.geo==="outside")||x.settings.source==="combined_expanded")));
 if(selected.length!==4)throw Error("arms mismatch");
 let genera=uniq(selected.flatMap(x=>x.pairs.flatMap(p=>[gen(p.a),gen(p.b)]))).sort(), blocks=Array.from({length:3},(_,i)=>genera.filter((g,j)=>j%3===i));
 let audit={pairChecks:0,cliqueChecks:0,maxYError:0,maxXError:0,rows:0};
 function stat(panels){let sp=uniq(panels.flatMap(p=>p.rows.map(x=>x.species))), pr=uniq(panels.flatMap(p=>p.rows.flatMap((a,i)=>p.rows.slice(i+1).map(b=>pair(a.species,b.species)))));return {panels:panels.length,rows:panels.reduce((s,p)=>s+p.rows.length,0),forests:uniq(panels.map(p=>p.forest)).length,taxa:sp.length,genera:uniq(sp.map(gen)).length,pairs:pr.length,records:panels.reduce((s,p)=>s+p.rows.reduce((q,r)=>q+r.n,0),0)}}
 const informative=rows=>rows.length>=2&&rows.some(r=>r.k>0)&&rows.some(r=>r.n-r.k>0);
 const okTrain=s=>s.forests>=3&&s.taxa>=5&&s.pairs>=15;
 const arms=selected.map(a=>{
 let traits=new Map((a.settings.mode==="full"?full:d5).map(t=>[t.species,a.settings.mode==="full"?[Math.log(t.FL),Math.log(t.LD3/t.FL),Math.log(t.LD5/t.FL)]:[Math.log(t.FL),Math.log(t.R5)]]));
 let profile=new Map(a.profiles.filter(x=>x.eligible).map(x=>[x.forest+"|"+x.species,x.score]));let groups=new Map;
 for(let p of a.pairs){let id=panel(p.forest,p.condition);if(!groups.has(id))groups.set(id,[]);groups.get(id).push(p)}
 let panels=[...groups].map(([id,ps])=>{let first=ps[0],names=uniq(ps.flatMap(p=>[p.a,p.b])).sort();if(ps.length!==names.length*(names.length-1)/2||uniq(ps.map(p=>pair(p.a,p.b))).length!==ps.length)throw Error("not a clique "+id);audit.cliqueChecks++;
 let rows=names.map(s=>{let f=fm.get(key(first.forest,first.condition,s));if(!f||f.length!==1)throw Error("field match "+id+" "+s);let r=f[0],n=+r.records,k=+r.high,e=+r.effort_ratio,food=profile.get(first.forest+"|"+s),x=[...(traits.get(s)||[]),food];if(!Number.isInteger(n)||!Number.isInteger(k)||!Number.isInteger(+r.low)||n!==k+(+r.low)||!(e>0)||!x.every(Number.isFinite))throw Error("invalid source");audit.rows++;return {species:s,n,k,e,x}});
 if(rows.some(r=>Math.abs(r.e-rows[0].e)>1e-9))throw Error("effort mismatch");
 let m=new Map(rows.map(r=>[r.species,r]));for(let p of ps){let u=m.get(p.a),v=m.get(p.b),y=Math.log((u.k+.5)/(u.n-u.k+.5))-Math.log((v.k+.5)/(v.n-v.k+.5));audit.maxYError=Math.max(audit.maxYError,Math.abs(y-p.y));audit.maxXError=Math.max(audit.maxXError,...u.x.map((x,i)=>Math.abs(x-v.x[i]-p.x[i])));audit.pairChecks++;}
 return {id,forest:first.forest,condition:first.condition,rows};});
 if(audit.maxXError>1e-9||audit.maxYError>1e-9)throw Error("pair replay mismatch");
 const restrict=(p,rows)=>({...p,rows});
 let modes={};for(let mode of ["strict","forest"]){let folds=[],excluded=[],eligible=[],scored=[];for(let f of uniq(panels.map(p=>p.forest))){for(let b of mode==="strict"?[0,1,2]:[-1]){
 let held=b<0?null:blocks[b],train=panels.filter(p=>p.forest!==f).map(p=>restrict(p,p.rows.filter(r=>!held||!held.includes(gen(r.species))))).filter(p=>informative(p.rows));let s=stat(train),ok=okTrain(s),test=[];
 for(let p of panels.filter(p=>p.forest===f)){let rows=p.rows.filter(r=>!held||held.includes(gen(r.species)));if(!rows.length)continue;let t=restrict(p,rows),reason=rows.length<2?"singleton":uniq(rows.map(r=>gen(r.species))).length<2?"single_genus":!informative(rows)?"one_layer":"";
 if(reason){excluded.push({panel:p.id,block:b,rows:rows.length,reason});continue}eligible.push(t);test.push(t);if(ok)scored.push(t)}
 if(test.length)folds.push({forest:f,block:b,train:s,test:stat(test),ok,trainPanels:train.map(p=>({id:p.id,rows:p.rows.map(r=>r.species)})),testPanels:test.map(p=>({id:p.id,rows:p.rows.map(r=>r.species)}))});
 }}
 let e=stat(eligible),s=stat(scored),coverage=e.rows?s.rows/e.rows:0,broad=s.forests>=5&&s.taxa>=10&&s.pairs>=20&&coverage>=.7;
 modes[mode]={eligible:e,scored:s,coverage,rosterCoverage:s.rows/stat(panels).rows,pass:broad,excluded,folds};}
 return {settings:a.settings,input:stat(panels),panels,modes};});
 return {blocks,audit,arms};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(census(...process.argv.slice(2).map(x=>fs.readFileSync(x,'utf8')))));}
module.exports=census;
