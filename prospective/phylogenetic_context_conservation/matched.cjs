function matched(rows,K,ks,B=9999,seed=81705){
 const avg=a=>a.reduce((s,x)=>s+x,0)/a.length;
 let forest=new Map;for(let r of rows){if(!forest.has(r.forest))forest.set(r.forest,new Map);let m=forest.get(r.forest);if(!m.has(r.tip))m.set(r.tip,[]);m.get(r.tip).push(r.y)}
 for(let m of forest.values())for(let [s,y] of m)m.set(s,avg(y));
 const names=[...forest.keys()].sort(),tips=[...new Set(rows.map(r=>r.tip))].sort((a,b)=>a-b),ix=new Map(tips.map((t,i)=>[t,i])),pairs=[];
 for(let i=0;i<names.length;i++)for(let j=i+1;j<names.length;j++){let a=forest.get(names[i]),b=forest.get(names[j]),shared=[...a.keys()].filter(t=>b.has(t)).sort((a,b)=>a-b);if(shared.length<5)continue;let d=shared.map(t=>a.get(t)-b.get(t)),p=[],x=[];for(let q=0;q<shared.length;q++)for(let w=q+1;w<shared.length;w++){p.push([ix.get(shared[q]),ix.get(shared[w])]);x.push((d[q]-d[w])**2)}let m=avg(x),xc=x.map(v=>v-m),sd=Math.sqrt(xc.reduce((s,v)=>s+v*v,0));pairs.push({f1:names[i],f2:names[j],n:shared.length,shared,d,p,xc,sd})}
 const dm=k=>tips.map(a=>Float64Array.from(tips,b=>1-k[a][b])),D=dm(K),id=tips.map((_,i)=>i);
 function corr(p,D,perm){if(!(p.sd>0))return null;let sum=0,sq=0,cross=0;for(let i=0;i<p.p.length;i++){let [a,b]=p.p[i],v=D[perm[a]][perm[b]];sum+=v;sq+=v*v;cross+=p.xc[i]*v}let ss=sq-sum*sum/p.p.length;return ss>1e-14?cross/(Math.sqrt(ss)*p.sd):null}
 function summary(pairs,values){let use=pairs.map((p,i)=>({p,v:values[i]})).filter(x=>x.v!==null),degree=new Map;for(let {p} of use){for(let f of [p.f1,p.f2])degree.set(f,(degree.get(f)||0)+1)}let total=0,w=0;for(let {p,v} of use){let wi=(1/degree.get(p.f1)+1/degree.get(p.f2))/(2*degree.size);total+=wi*v;w+=wi}return {stat:w>0?total/w:null,defined:use.length,incident_forests:degree.size}}
 const values=pairs.map(p=>corr(p,D,id)),main=summary(pairs,values),individual=ks.map((k,i)=>({tree:i+1,...summary(pairs,pairs.map(p=>corr(p,dm(k),id)))}));
 const loo=names.map(f=>{let keep=pairs.map((p,i)=>({p,v:values[i]})).filter(x=>x.p.f1!==f&&x.p.f2!==f);return {omit:f,...summary(keep.map(x=>x.p),keep.map(x=>x.v))}});
 let rng=seed>>>0;function uniform(){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return ((rng>>>0)+.5)/4294967296}
 let exceed=0,valid=0,s=0,sq=0;for(let b=0;b<B;b++){let perm=id.slice();for(let i=perm.length-1;i>0;i--){let j=Math.floor(uniform()*(i+1));[perm[i],perm[j]]=[perm[j],perm[i]]}let r=summary(pairs,pairs.map(p=>corr(p,D,perm))).stat;if(r!==null){valid++;exceed+=+(r>=main.stat);s+=r;sq+=r*r}}
 return {rows:rows.length,taxa:tips.length,forests:names.length,pairs:pairs.length,...main,individual,loo,permutation:{B,valid,exceed,p:(1+exceed)/(1+valid),mean:s/valid,sd:Math.sqrt(sq/valid-(s/valid)**2)},ledger:pairs.map((p,i)=>({f1:p.f1,f2:p.f2,n:p.n,shared:p.shared,changes:p.d,correlation:values[i]}))}
}
module.exports={matched};
