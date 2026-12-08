function run(csv,supply){
 const parse=s=>{let l=s.trim().split(/\r?\n/),h=l.shift().split(",");return l.map((r,i)=>{let x=r.split(",");if(x.length!==h.length)throw Error("csv width "+i);return Object.fromEntries(h.map((k,j)=>[k,x[j]]));});},sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length;
 const target=new Set(["artibeus_concolor","artibeus_lituratus","artibeus_obscurus","artibeus_planirostris","carollia_brevicauda","carollia_perspicillata","chiroderma_villosum","glossophaga_soricina","rhinophylla_pumilio"]);
 const a=parse(csv).filter(r=>r.habitat==="tf"&&!r.species.includes("sp.")),rows=[];
 for(const species of [...new Set(a.map(r=>r.species))].sort()){const v=a.filter(r=>r.species===species),d=v.find(r=>r.season==="dry"),w=v.find(r=>r.season==="wet");if(v.length!==2||!d||!w)throw Error("season key");const [dl,dh,wl,wh]=[+d.low,+d.high,+w.low,+w.high];if(![dl,dh,wl,wh].every(x=>Number.isInteger(x)&&x>=0)||+d.effort_ratio!==.3||+w.effort_ratio!==.3)throw Error("counts/effort");rows.push({species,dl,dh,wl,wh,nd:dl+dh,nw:wl+wh,u:dh+wh,delta:Math.log((wh+.5)/(wl+.5))-Math.log((dh+.5)/(dl+.5))});}
 const f=parse(supply),d=f.find(r=>r.habitat==="tf"&&r.season==="dry"),w=f.find(r=>r.habitat==="tf"&&r.season==="wet"),keyA="A_axis_high_caption_low",keyB="B_axis_low_caption_high";const axis=Math.log((+w[keyA]/+w[keyB])/(+d[keyA]/+d[keyB]));
 const audit={marginal_sum:0,conditional_expectation:0,enumeration_mass:0,enumeration_expectation:0,theta_fit:0,max_error:0};
 function check(k,x,y,tol=1e-9){audit[k]++;let e=Math.abs(x-y);audit.max_error=Math.max(audit.max_error,e);if(!Number.isFinite(e)||e>tol)throw Error(k+" "+x+" != "+y);}
 const fact=[0];function lf(n){for(let i=fact.length;i<=n;i++)fact.push(fact[i-1]+Math.log(i));return fact[n];}function lc(n,k){return lf(n)-lf(k)-lf(n-k);}
 const conv=(a,b)=>{const z=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];return z;};
 function model(rr){
  let weights=rr.map(r=>{const lo=Math.max(0,r.u-r.nd),hi=Math.min(r.u,r.nw),logs=Array.from({length:hi-lo+1},(_,i)=>lc(r.nw,lo+i)+lc(r.nd,r.u-lo-i)),max=Math.max(...logs),a=Array(hi+1).fill(0);for(let i=lo;i<=hi;i++)a[i]=Math.exp(logs[i-lo]-max);return{lo,hi,a};});
  const m=rr.length,T=sum(rr.map(r=>r.wh)),pre=[[1]],suf=Array(m+1);suf[m]=[1];for(let i=0;i<m;i++)pre.push(conv(pre[i],weights[i].a));for(let i=m-1;i>=0;i--)suf[i]=conv(weights[i].a,suf[i+1]);let Z=pre[m][T];if(!(Z>0))throw Error("zero joint support");
  const margins=weights.map((v,i)=>{let other=conv(pre[i],suf[i+1]),p=v.a.map((w,x)=>w*(other[T-x]||0)/Z),E=sum(p.map((w,x)=>w*x)),V=sum(p.map((w,x)=>w*(x-E)**2));check("marginal_sum",sum(p),1);return{species:rr[i].species,E,V,observed:rr[i].wh,p};});
  check("conditional_expectation",sum(margins.map(x=>x.E)),T);
  const active=margins.filter(x=>x.V>1e-12).length;
  // Count feasible allocations, capped at threshold +1; integer DP independent of weights.
  let c=[1];for(const w of weights){let t=Array(c.length+w.hi).fill(0);for(let i=0;i<c.length;i++)if(c[i])for(let j=w.lo;j<=w.hi;j++)t[i+j]=Math.min(2000001,t[i+j]+c[i]);c=t;}
  const states=c[T],obsW=rr.reduce((p,r,i)=>p*weights[i].a[r.wh],1),stat=x=>sum(x.map((v,i)=>margins[i].V>1e-12?(v-margins[i].E)**2/margins[i].V:0)),obsS=stat(rr.map(r=>r.wh));
  const tilt=theta=>{let base=pre[m],logs=base.map((p,x)=>p>0?Math.log(p)+theta*x:-Infinity),max=Math.max(...logs),q=logs.map(l=>Math.exp(l-max)),z=sum(q);return q.map(v=>v/z);},loT=sum(weights.map(w=>w.lo)),hiT=sum(weights.map(w=>w.hi)),bisect=(fn,y,increasing=true)=>{let lo=-100,hi=100;for(let i=0;i<180;i++){let mid=(lo+hi)/2;if((fn(mid)<y)===increasing)lo=mid;else hi=mid;}return (lo+hi)/2;};
  const expT=t=>sum(tilt(t).map((p,x)=>p*x)),theta=T===loT?null:T===hiT?null:bisect(expT,T),low=T===loT?null:bisect(t=>sum(tilt(t).slice(T)),.025),high=T===hiT?null:bisect(t=>sum(tilt(t).slice(0,T+1)),.025,false);
  if(theta!==null)check("theta_fit",expT(theta),T,1e-7);
  const common={observed_wet_upper:T,possible:[loT,hiT],log_odds:theta,odds_ratio:theta===null?null:Math.exp(theta),boundary:T===loT?"zero":T===hiT?"infinity":null,interval95_log:[low,high],interval95_OR:[low===null?0:Math.exp(low),high===null?null:Math.exp(high)]};
  if(active<2||states<2)return{status:"support_stop",states,active,common,margins};
  let tail=0,tailS=0,mass=0,n=0,exp=Array(m).fill(0),obsLog=Math.log(obsW);
  if(states<=2000000){
   const x=Array(m).fill(0);
   function rec(i,left,prod,ss){if(i===m){if(left!==0)return;const p=prod/Z;n++;mass+=p;for(let j=0;j<m;j++)exp[j]+=p*x[j];if(Math.log(prod)<=obsLog+1e-10)tail+=p;if(ss>=obsS-1e-10)tailS+=p;return;}
    let v=weights[i],mg=margins[i];for(let k=v.lo;k<=v.hi&&k<=left;k++){if(!(suf[i+1][left-k]>0))continue;x[i]=k;rec(i+1,left-k,prod*v.a[k],ss+(mg.V>1e-12?(k-mg.E)**2/mg.V:0));}}
   rec(0,T,1,0);check("enumeration_mass",mass,1,1e-8);for(let i=0;i<m;i++)check("enumeration_expectation",exp[i],margins[i].E,1e-7);if(n!==states)throw Error("state count");return{status:"scored",mode:"exact",states,active,common,probability_order_p:Math.min(1,tail),standardized_tail_p:Math.min(1,tailS),observed_probability:obsW/Z,observed_stat:obsS,margins:margins.map(({p,...r})=>r),mass};
  }
  let seed=81714;function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296;}
  for(let it=0;it<100000;it++){let left=T,x=[],prod=1;for(let i=0;i<m;i++){let v=weights[i],tot=suf[i][left],r=rand()*tot,k=v.lo,last=v.lo;for(;k<=v.hi;k++){let w=v.a[k]*(suf[i+1][left-k]||0);if(w>0)last=k;r-=w;if(r<=0&&w>0)break;}if(k>v.hi)k=last;x.push(k);left-=k;prod*=v.a[k];}if(left!==0)throw Error("draw support");if(Math.log(prod)<=obsLog+1e-10)tail++;if(stat(x)>=obsS-1e-10)tailS++;}
  return{status:"scored",mode:"conditional_mc",states_capped:states,active,common,probability_order_p:(tail+1)/100001,standardized_tail_p:(tailS+1)/100001,observed_probability:obsW/Z,observed_stat:obsS,margins:margins.map(({p,...r})=>r),draws:100000};
 }
 const scenarios={};for(const roster of ["IPS9","all"])for(const cut of [5,10,25]){let r=rows.filter(x=>(roster==="all"||target.has(x.species))&&x.nd>=cut&&x.nw>=cut);if(r.length<2){scenarios[roster+"|"+cut]={n:r.length,status:"roster_stop",rows:r};continue;}const v=model(r),pairs=[];for(let i=0;i<r.length;i++)for(let j=i+1;j<r.length;j++){let q=model([r[i],r[j]]);pairs.push({a:r[i].species,b:r[j].species,difference:r[i].delta-r[j].delta,status:q.status,p:q.probability_order_p??null,states:q.states??null});}
  let order=pairs.filter(x=>x.p!==null).sort((a,b)=>a.p-b.p),prev=0;order.forEach((x,i)=>{prev=Math.max(prev,Math.min(1,x.p*(order.length-i)));x.holm=prev;});scenarios[roster+"|"+cut]={n:r.length,rows:r,...v,pairs,holm_rejections:order.filter(x=>x.holm<.05).length};}
 return{protocol:"c9386897cbd4fa22a7f17d3d6ba5a14b14da4574",resource_illustration:{A_upper:axis,B_upper:-axis,A_upper_OR:Math.exp(axis),B_upper_OR:Math.exp(-axis),scope:"approximate digitized source with unresolved label conflict; unit elasticity not fitted"},scenarios,audit};
}
if(require.main===module){const fs=require("fs");fs.writeFileSync(process.argv[4],JSON.stringify(run(fs.readFileSync(process.argv[2],"utf8"),fs.readFileSync(process.argv[3],"utf8")),null,2));}
module.exports=run;
