function analyze(data){
 const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,assert=(x,m)=>{if(!x)throw Error(m)},uniq=a=>[...new Set(a)],L=["understory","subcanopy","canopy"];
 function parse(txt){let lines=txt.split(/\r?\n/).filter(x=>x.trim()!==""),head=lines.shift().split("\t").map(x=>x.trim()),bats=head.slice(1),plants=[],m={};assert(head[0]===""&&uniq(bats).length===bats.length,"header");for(let line of lines){let cols=line.split("\t").map(x=>x.trim()),p=cols.shift();assert(p&&!plants.includes(p)&&cols.length===bats.length,"row");plants.push(p);m[p]={};for(let i=0;i<bats.length;i++){assert(/^\d+$/.test(cols[i]),"count");m[p][bats[i]]=+cols[i]}}return {bats,plants,m}}
 let mats=Object.fromEntries(Object.entries(data).map(([k,v])=>[k,parse(v)])),bats=uniq(L.flatMap(l=>mats[l].bats)).sort(),plants=uniq(L.flatMap(l=>mats[l].plants)).sort(),n=(l,b,p)=>mats[l].m[p]?.[b]??0;
 let audit={cells:0,total:L.map(l=>sum(plants.flatMap(p=>bats.map(b=>n(l,b,p))))),named:sum(L.flatMap(l=>plants.filter(p=>p.includes("_")).flatMap(p=>bats.map(b=>n(l,b,p)))))};
 for(let b of uniq([...bats,...mats.pooled.bats]))for(let p of uniq([...plants,...mats.pooled.plants])){assert(sum(L.map(l=>n(l,b,p)))===n("pooled",b,p),"pool");audit.cells++}
 assert(audit.total.join(",")==="154,109,61"&&audit.named===293,"count audit");
 let arms=[];let tol=1e-12;
 for(let [name,cut,literal,two] of [["primary",10,false,false],["min5",5,false,false],["min20",20,false,false],["literal",10,true,false],["two_band",10,false,true]]){
  let food=uniq(plants.map(p=>literal?p:p.includes("_")?p.split("_")[0]:null).filter(x=>x!==null)).sort(),nl=two?2:3,nf=food.length,table={};
  for(let b of bats){let x=new Float64Array(nl*nf);for(let [i,l] of L.entries())for(let p of plants){let k=literal?p:p.includes("_")?p.split("_")[0]:null;if(k!==null)x[(two?Math.min(i,1):i)*nf+food.indexOf(k)]+=n(l,b,p)}table[b]=Array.from(x)}
  let spp=bats.filter(b=>sum(table[b])>=cut&&Array.from({length:nl},(_,i)=>sum(table[b].slice(i*nf,(i+1)*nf))).filter(x=>x>0).length>=2);
  function marg(x){let N=sum(x),p=x.map(z=>z/N),r=Array(nf).fill(0),q=Array(nl).fill(0);for(let i=0;i<nl;i++)for(let j=0;j<nf;j++){r[j]+=p[i*nf+j];q[i]+=p[i*nf+j]}return {N,p,r,q,s:q.flatMap(q=>r.map(r=>q*r))}}
  let mm=Object.fromEntries(spp.map(b=>[b,marg(table[b])])),ov=(x,y)=>sum(x.map((v,i)=>Math.min(v,y[i]))),pairs=[];
  for(let i=0;i<spp.length;i++)for(let j=i+1;j<spp.length;j++){let a=spp[i],b=spp[j],x=mm[a],y=mm[b],H=ov(x.r,y.r),Z=ov(x.q,y.q),S=ov(x.s,y.s),J=ov(x.p,y.p);assert(J<=H+tol&&S<=H+tol&&J<=Z+tol&&S<=Z+tol,"overlap");pairs.push({a,b,H,Z,S,J,product:H*Z,d:J-S,abs:Math.abs(J-S)})}
  if(!pairs.length){arms.push({name,cut,species:spp,stop:true});continue}
  let agg=p=>{let o={pairs:p.length};for(let k of ["H","Z","S","J","product","d","abs"])o[k]=mean(p.map(x=>x[k]));o.loss_J=1-o.J/o.H;o.loss_S=1-o.S/o.H;o.pos=p.filter(x=>x.d>tol).length;o.neg=p.filter(x=>x.d< -tol).length;return o};
  let summary=agg(pairs),leave=Object.fromEntries(spp.map(b=>[b,agg(pairs.filter(x=>x.a!==b&&x.b!==b))])),best=[];
  for(let a of spp){let p=pairs.filter(x=>x.a===a||x.b===a),bset=k=>{let mx=Math.max(...p.map(x=>x[k]));return p.filter(x=>x[k]>=mx-tol).map(x=>x.a===a?x.b:x.a)};let H=bset("H"),S=bset("S"),J=bset("J");best.push({a,H,S,J,S_J_change:!S.some(x=>J.includes(x)),H_J_change:!H.some(x=>J.includes(x))})}
  let seed=20261209;function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed+.5)/4294967296}
  const slots={},labels={};for(let b of spp){slots[b]=[];labels[b]=[];let x=table[b];for(let i=0;i<nl;i++)for(let j=0;j<nf;j++)for(let k=0;k<x[i*nf+j];k++){slots[b].push(i);labels[b].push(j)}}
  let D=[],A=[];for(let k=0;k<4999;k++){let probs={};for(let b of spp){let z=labels[b].slice(),x=Array(nl*nf).fill(0);for(let i=z.length-1;i>0;i--){let j=Math.floor(rnd()*(i+1));[z[i],z[j]]=[z[j],z[i]]}for(let i=0;i<z.length;i++)x[slots[b][i]*nf+z[i]]++;probs[b]=x.map(v=>v/z.length);if(k===0){let m=marg(x);assert(m.r.every((v,j)=>Math.abs(v-mm[b].r[j])<tol)&&m.q.every((v,j)=>Math.abs(v-mm[b].q[j])<tol),"null margins")}}
   let d=pairs.map(p=>ov(probs[p.a],probs[p.b])-p.S);D.push(mean(d));A.push(mean(d.map(Math.abs)))}
  let md=mean(D),ma=mean(A),quant=(a,p)=>a.slice().sort((a,b)=>a-b)[Math.floor((a.length-1)*p)];
  let nulls={mean_d:md,d95:[quant(D,.025),quant(D,.975)],p_centered:(1+D.filter(x=>Math.abs(x-md)>=Math.abs(summary.d-md)-tol).length)/5000,mean_abs:ma,abs95:[quant(A,.025),quant(A,.975)],p_abs:(1+A.filter(x=>x>=summary.abs-tol).length)/5000};
  arms.push({name,cut,literal,two,species:spp,counts:spp.map(b=>({species:b,N:mm[b].N,layers:mm[b].q.map(v=>Math.round(v*mm[b].N))})),summary,nulls,leave,best,pairs,support:spp.length>=5})
 }
 return {audit,bats,plants,arms}
}
if(require.main===module){const fs=require('node:fs');const names=['understory','subcanopy','canopy','pooled'];const data=Object.fromEntries(names.map((n,i)=>[n,fs.readFileSync(process.argv[i+2],'utf8')]));console.log(JSON.stringify(analyze(data),null,2));}
module.exports=analyze;
