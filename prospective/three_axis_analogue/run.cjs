const fs=require('fs'),crypto=require('crypto');
function analyze(resource,height,horizontal){
 const parse=s=>{const lines=s.trim().split(/\r?\n/),parse=l=>l.split(",").map(x=>x.replace(/^"|"$/g,"")),h=parse(lines.shift());return lines.map((l,i)=>{let a=parse(l);if(a.length!==h.length)throw Error("CSV row "+i);return Object.fromEntries(h.map((k,j)=>[k,a[j]]))})};
 const norm=s=>s.toLowerCase().replaceAll("_"," ").trim(),gen=s=>s.split(" ")[0],pair=(a,b)=>[a,b].sort().join("|"),mean=a=>a.length?a.reduce((s,v)=>s+v,0)/a.length:null;
 const group=(a,key)=>{let m=new Map;for(let x of a){let k=key(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 const hs=parse(height).filter(x=>x.method==="capture"&&x.cut==="5"),ht=new Map(hs.map(x=>[norm(x.species),+x.conditional_mode])),ho=parse(horizontal),hm=new Map(ho.map(x=>[pair(norm(x.a),norm(x.b)),{range:+x.range_Jaccard,climate:+x.climate_D}]));
 if(hs.length!==ht.size||ho.length!==hm.size||[...ht.values()].some(x=>!Number.isFinite(x))||[...hm.values()].some(x=>Object.values(x).some(y=>!Number.isFinite(y)||y<0||y>1)))throw Error("source map invalid");
 const raw=parse(resource),world=raw.filter(x=>x.domain==="resource"&&x.lineage==="new_world").map(x=>({...x,focal:norm(x.focal),alternative:norm(x.alternative),focal_n:+x.focal_n,alternative_n:+x.alternative_n,coverage:+x.coverage,jaccard:+x.jaccard,shared:+x.shared}));
 if(world.some(x=>x.focal===x.alternative||!Number.isFinite(x.coverage)||Math.abs(x.shared/x.focal_n-x.coverage)>1e-10))throw Error("invalid resource coverage");
 const matches=world.filter(x=>ht.has(x.focal)&&ht.has(x.alternative)&&hm.has(pair(x.focal,x.alternative))).map(x=>({...x,vertical:-Math.abs(ht.get(x.focal)-ht.get(x.alternative)),...hm.get(pair(x.focal,x.alternative))}));
 const choose=(n,k)=>{if(k<0||k>n)return 0;let x=1;for(let i=1;i<=Math.min(k,n-k);i++)x=x*(n-i+1)/i;return x};
 function randmax(values,k){const s=values.slice().sort((a,b)=>a-b),n=s.length;if(k<1||k>n)throw Error("subset k");let denom=choose(n,k),z=0,p=0;for(let j=k-1;j<n;j++){let w=choose(j,k-1)/denom;z+=w*s[j];p+=w}if(Math.abs(p-1)>1e-10)throw Error("weights");return z}
 function top(g,key,k){let t=g.map(r=>r[key]).sort((a,b)=>b-a)[k-1];return g.filter(r=>r[key]>=t-1e-10)}
 const intersect=(a,b)=>{let s=new Set(b.map(r=>r.alternative));return a.filter(x=>s.has(x.alternative))};
 function summary(blocks,keys){const groups=group(blocks,b=>b.group);let summaries=[];for(const [g,bb] of groups){const focals=group(bb,b=>b.focal),values={group:g,blocks:bb.length,focals:focals.size};for(const k of keys)values[k]=mean([...focals.values()].map(ff=>mean(ff.map(b=>b[k]))));summaries.push(values)}
 return {groups:summaries,mean:Object.fromEntries(keys.map(k=>[k,mean(summaries.map(x=>x[k]))])),leave_one_group:Object.fromEntries(keys.map(k=>[k,summaries.length>1?summaries.map((x,i)=>({excluded:x.group,value:mean(summaries.filter((_,j)=>j!==i).map(y=>y[k]))})):[]]))}}
 const allkeys=["n","nh","nv","nj","empty","hv_jaccard","top1_disagree","top1_chance_disagree","top1_excess_disagree"];
 const jointkeys=["all_max","h_max","v_max","j_max","rand_h","rand_v","rand_j","loss_h","loss_v","loss_j","excess_h","excess_v","excess_j","resource_best_in_j","rand_best_in_j"];
 function calc({min=3,restrict="all",geo="range",metric="coverage"}){
 const base=matches.filter(x=>x.focal_n>=min&&x.alternative_n>=min&&(restrict!=="different_genus"||gen(x.focal)!==gen(x.alternative))&&(restrict!=="common"||x.in_common_pool==="true")),blocks=[],ledger=[];
 const blocks0=group(base,x=>[x.group,x.area,x.focal].join("|"));
 for(const [key,g] of blocks0){if(new Set(g.map(x=>x.alternative)).size!==g.length)throw Error("duplicate "+key);if(g.length<3)continue;let n=g.length,k=Math.ceil(n/2),h=top(g,geo,k),v=top(g,"vertical",k),j=intersect(h,v),h1=top(g,geo,1),v1=top(g,"vertical",1),a=1*!(intersect(h1,v1).length),chance=choose(n-h1.length,v1.length)/choose(n,v1.length);
 let o={group:g[0].group,area:g[0].area,focal:g[0].focal,n,nh:h.length,nv:v.length,nj:j.length,empty:+!j.length,hv_jaccard:j.length/(h.length+v.length-j.length),top1_disagree:a,top1_chance_disagree:chance,top1_excess_disagree:a-chance};
 if(j.length){let f=x=>Math.max(...x.map(r=>r[metric])),s=g.map(r=>r[metric]),best=top(g,metric,1);Object.assign(o,{all_max:f(g),h_max:f(h),v_max:f(v),j_max:f(j),rand_h:randmax(s,h.length),rand_v:randmax(s,v.length),rand_j:randmax(s,j.length),resource_best_in_j:+(intersect(j,best).length>0),rand_best_in_j:1-choose(n-best.length,j.length)/choose(n,j.length)});
 for(const a of ["h","v","j"]){o["loss_"+a]=o.all_max-o[a+"_max"];o["excess_"+a]=o["rand_"+a]-o[a+"_max"];}
 }
 blocks.push(o);
 ledger.push({...o,candidates:g.map(r=>({species:r.alternative,resource:r[metric],horizontal:r[geo],vertical:r.vertical,H:h.includes(r),V:v.includes(r),J:j.includes(r)}))});
 }
 const joint=blocks.filter(b=>!b.empty),support={rows:base.length,eligible_rows:blocks.reduce((s,b)=>s+b.n,0),blocks:blocks.length,groups:new Set(blocks.map(b=>b.group)).size,areas:new Set(blocks.map(b=>b.area)).size,focals:new Set(blocks.map(b=>b.focal)).size,species:new Set(base.flatMap(x=>[x.focal,x.alternative])).size,joint_blocks:joint.length,joint_groups:new Set(joint.map(b=>b.group)).size,joint_focals:new Set(joint.map(b=>b.focal)).size};
 return {setting:{min,restrict,geo,metric},support,all:summary(blocks,allkeys),joint:summary(joint,jointkeys),ledger};
 }
 const settings=[{}, {restrict:"different_genus"},{restrict:"common"},{min:1},{min:5},{geo:"climate"},{metric:"jaccard"}],arms=settings.map(calc);
 return {inventory:{raw:raw.length,new_world_resource:world.length,height_species:ht.size,horizontal_pairs:hm.size,height_matched:world.filter(x=>ht.has(x.focal)&&ht.has(x.alternative)).length,joint_matched:matches.length},arms};
}
const paths=process.argv.slice(2);if(paths.length!==4)throw Error('node run.cjs resource.csv height.csv horizontal.csv result.json');const hashes=["55717bfb7ddee5981ebf8bc3aebcf76b8cb76d16","e251d2323b912bf40185619fec11f902a2ad0348","c0ea37cad74cfdd93ce25b1e738347f86698c9b5"];const data=paths.slice(0,3).map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')!==hashes[i])throw Error('source blob mismatch');return b.toString('utf8')});fs.writeFileSync(paths[3],JSON.stringify(analyze(...data),null,2)+'\n',{flag:'wx'});
