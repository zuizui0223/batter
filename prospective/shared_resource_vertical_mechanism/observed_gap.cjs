const fs=require('fs'),crypto=require('crypto');
function analyze(capture,food,trait){
function csv(s){let a=[],r=[],v="",q=false;for(let i=0;i<=s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else if(i===s.length)throw Error("quote");else v+=c}else if(c==='"'){if(v)throw Error("field quote");q=true}else if(c===","||c==="\n"||c==="\r"||i===s.length){r.push(v);v="";if(c===",")continue;if(c==="\r"&&s[i+1]==="\n")i++;if(r.some(x=>x!==""))a.push(r);r=[]}else v+=c}let h=a.shift();return a.map(r=>{if(h.length!==r.length)throw Error("width");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,uniq=a=>[...new Set(a)],gb=(a,f)=>{let m=new Map;for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},gen=s=>s.split("_")[0],pair=(a,b)=>[a,b].sort().join("|"),bool=x=>String(x).toLowerCase()==="true",num=x=>x!==""&&Number.isFinite(+x)?+x:null,check=(x,m)=>{if(!x)throw Error(m)};
const raw=csv(capture),F=csv(food),T=csv(trait),tm=new Map(T.map(r=>[r.species,r]));check(raw.length===1037&&F.length===965&&T.length===80&&tm.size===80,"source rows");
const cap=raw.filter(r=>r.method==="capture").map(r=>({...r,pair:pair(r.a,r.b),genera:uniq([gen(r.a),gen(r.b)]).sort(),y:Math.abs(+r.upper_a-(+r.upper_b)),age:num(r.age_ma)}));
check(new Set(cap.map(r=>r.forest+"|"+r.pair)).size===cap.length&&cap.every(r=>Math.abs(r.y-(1-(+r.vertical_d)))<1e-9&&r.y>=0&&r.y<=1),"capture rows");
check(F.every(r=>r.pair===pair(r.a,r.b)),"food pair identity");
const settings=[{id:"primary"},{id:"two_studies",studies:2},{id:"min1",min:1},{id:"include_confirmed",confirmed:true}];
const models={B:[],A:[0],W:[1],S:[2],AW:[0,1],AS:[0,2],AWS:[0,1,2]};
let maxGrad=0,fitCount=0;
function solve(A,b){let m=A.map((r,i)=>[...r,b[i]]);for(let i=0;i<b.length;i++){let j=i;for(let k=i+1;k<b.length;k++)if(Math.abs(m[k][i])>Math.abs(m[j][i]))j=k;[m[i],m[j]]=[m[j],m[i]];let q=m[i][i];if(Math.abs(q)<1e-12)throw Error("singular");m[i]=m[i].map(x=>x/q);for(let k=0;k<b.length;k++)if(k!==i){let q=m[k][i];m[k]=m[k].map((x,j)=>x-q*m[i][j])}}return m.map(r=>r.at(-1))}
function support(rows){return {rows:rows.length,forests:uniq(rows.map(r=>r.forest)).length,pairs:uniq(rows.map(r=>r.pair)).length,species:uniq(rows.flatMap(r=>[r.a,r.b])).length,genera:uniq(rows.flatMap(r=>r.genera)).length}}
function fit(tr,indices){const g=gb(tr,r=>r.forest),w=tr.map(r=>1/g.size/g.get(r.forest).length),mu=indices.map(j=>sum(tr.map((r,i)=>w[i]*r.x[j]))),sd=indices.map((j,k)=>Math.sqrt(sum(tr.map((r,i)=>w[i]*(r.x[j]-mu[k])**2)))),vec=r=>[1,...indices.map((j,k)=>sd[k]>1e-12?(r.x[j]-mu[k])/sd[k]:0)],X=tr.map(vec),n=1+indices.length,A=Array.from({length:n},(_,j)=>Array.from({length:n},(_,k)=>sum(X.map((x,i)=>w[i]*x[j]*x[k]))+(j===k&&j>0?.1:0))),b=Array.from({length:n},(_,j)=>sum(X.map((x,i)=>w[i]*x[j]*tr[i].y))),beta=solve(A,b);maxGrad=Math.max(maxGrad,...A.map((row,i)=>Math.abs(sum(row.map((v,j)=>v*beta[j]))-b[i])));fitCount++;return{beta,predict:r=>Math.min(1,Math.max(0,sum(vec(r).map((v,j)=>v*beta[j]))))}}
function calc(setting){const {min=3,studies=1,confirmed=false}=setting;
const f=F.filter(r=>bool(r.both_plant)&&+r.shared_species>0&&+r.n_a>=min&&+r.n_b>=min&&(r.admission==="NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED"||(confirmed&&r.admission==="EXCLUDE_CONFIRMED_PUBLICATION_OVERLAP"))),pg=gb(f,r=>r.pair),eligible=new Map([...pg].filter(([p,g])=>uniq(g.map(x=>x.study)).length>=studies));
const match=cap.filter(r=>eligible.has(r.pair)),data=[],excluded=[];
for(let r of match){let a=tm.get(r.a),b=tm.get(r.b),ar1=num(a?.["aspect.ratio"]??""),ar2=num(b?.["aspect.ratio"]??""),pf1=num(a?.["peak.f"]??""),pf2=num(b?.["peak.f"]??"");if(r.age===null||r.age<0||[ar1,ar2,pf1,pf2].some(x=>x===null||x<=0)){excluded.push({forest:r.forest,pair:r.pair,age:r.age,ar1,ar2,pf1,pf2});continue}data.push({...r,x:[Math.log1p(r.age),Math.abs(Math.log(ar1/ar2)),Math.abs(Math.log(pf1/pf2))],food_studies:uniq(eligible.get(r.pair).map(x=>x.study)).length})}
function cv(mode){let folds=gb(data,r=>mode==="strict"?r.forest+"|"+r.genera.join("|"):r.forest),scored=[],stops=[],fitRows=[];
for(let [key,te] of folds){let held=te[0].forest,gn=te[0].genera,tr=data.filter(r=>r.forest!==held&&(mode!=="strict"||!r.genera.some(x=>gn.includes(x)))),s=support(tr);
if(s.pairs<20||s.forests<3||s.genera<5){stops.push({key,test:te.length,train:s});continue}
check(!tr.some(r=>r.forest===held||(mode==="strict"&&r.genera.some(g=>gn.includes(g)))),"leakage");
let fits=Object.fromEntries(Object.entries(models).map(([m,j])=>[m,fit(tr,j)]));
fitRows.push({key,forest:held,train:s,test:te.length,beta:Object.fromEntries(Object.entries(fits).map(([m,f])=>[m,f.beta]))});
for(let r of te)scored.push({forest:r.forest,pair:r.pair,a:r.a,b:r.b,observed:r.y,age:r.x[0],AR:r.x[1],PF:r.x[2],...Object.fromEntries(Object.entries(fits).map(([m,f])=>[m,f.predict(r)]))});
}
let groups=[...gb(scored,r=>r.forest)].map(([forest,g])=>({forest,...support(g.map(r=>({...r,genera:[gen(r.a),gen(r.b)]}))),mse:Object.fromEntries(Object.keys(models).map(m=>[m,mean(g.map(r=>(r[m]-r.observed)**2))])),mae:Object.fromEntries(Object.keys(models).map(m=>[m,mean(g.map(r=>Math.abs(r[m]-r.observed)))]))}));
let sup=support(scored.map(r=>({...r,genera:uniq([gen(r.a),gen(r.b)])}))),coverage=data.length?scored.length/data.length:0,gate=sup.forests>=4&&sup.pairs>=10&&sup.species>=8&&coverage>=.7;
let mse=Object.fromEntries(Object.keys(models).map(m=>[m,mean(groups.map(g=>g.mse[m]))])),mae=Object.fromEntries(Object.keys(models).map(m=>[m,mean(groups.map(g=>g.mae[m]))])),gain=groups.map(g=>g.mse.A-g.mse.AWS),loo=groups.map((g,i)=>({forest:g.forest,gain:mean(gain.filter((_,j)=>j!==i))}));
return {mode,support:sup,coverage,gate,mse,mae,forest:groups,positive_forests:gain.filter(x=>x>0).length,loo,increment_pass:gate&&mean(gain)>0&&gain.filter(x=>x>0).length>=2*groups.length/3&&loo.every(x=>x.gain>0),stops,fitRows,scored};
}
return{setting,eligible_food:{rows:f.length,pairs:eligible.size,studies:uniq(f.map(r=>r.study)).length},matched:support(match),complete:support(data),excluded,strict:cv("strict"),ordinary:cv("ordinary"),data}
}
const arms=settings.map(calc);check(maxGrad<1e-10,"normal equation");return{source:{capture_rows:cap.length,food_rows:F.length,traits:T.length},audit:{ridge_fits:fitCount,max_normal_equation_error:maxGrad},arms}
}
const a=process.argv.slice(2);if(a.length!==4)throw Error('capture.csv food.csv trait.csv out.json');const sha=["48a6bd750ade86fb06e211c4dca60ba8e8f5c85f","3a1aa50b36890aa6853ae084feb847cb41071cd6","8a3a615e08a42f15df6baf319bd5393d13d801fa"];let t=a.slice(0,3).map((p,i)=>{let b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')!==sha[i])throw Error('source blob');return b.toString('utf8')});fs.writeFileSync(a[3],JSON.stringify(analyze(...t),null,2)+'\n',{flag:'wx'});
