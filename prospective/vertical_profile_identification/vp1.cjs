// Reproduce with Node: node vp1.cjs EXTERNAL_MULTILAYER_PROFILE_RESULT.json VP1_RESULT.json
function vp1(input){
  const ks=[1,1.25,1.5,2,3,4],cuts=[5,10,20],hs=[.5,.25,1],tol=1e-10;
  let checks=0,maxErr=0;
  const assert=(x,msg)=>{checks++;if(!x)throw Error(msg)};
  const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>a.length?sum(a)/a.length:null,norm=a=>{let s=sum(a);return a.map(x=>x/s)},range=a=>[Math.min(...a),Math.max(...a)],inside=(x,r)=>x>=r[0]-tol&&x<=r[1]+tol,clip=(x,a,b)=>Math.min(b,Math.max(a,x));
  function mom(q){let m=q[1]/2+q[2],w=1-q[1]/(4*m*(1-m)),v=sum(q.map((x,i)=>x*(i/2-m)**2))/(m*(1-m));let err=Math.abs(v-w);maxErr=Math.max(maxErr,err);assert(err<1e-9&&Math.abs(sum(q)-1)<1e-12&&q.every(x=>x>0)&&inside(w,[0,1]),"moment identity");return [m,w]}
  function roots(A,B,C){if(Math.abs(A)<1e-16)return Math.abs(B)<1e-16?[]:[-C/B];let d=B*B-4*A*C;if(d<0)return [];let q=-.5*(B+(B>=0?1:-1)*Math.sqrt(d));return Math.abs(q)<1e-30?[-B/(2*A)]:[q/A,C/q]}
  function bounds(p,K){let o=mom(p);if(K===1)return {M:[o[0],o[0]],W:[o[1],o[1]]};let vs=Array.from({length:6},(_,i)=>norm(p.map((x,j)=>x*((i+1)&(1<<j)?K:1))));let center=[mean(vs.map(q=>q[1]/2+q[2])),mean(vs.map(q=>q[1]))];vs.sort((a,b)=>Math.atan2(a[1]-center[1],a[1]/2+a[2]-center[0])-Math.atan2(b[1]-center[1],b[1]/2+b[2]-center[0]));let vals=vs.map(mom);
    for(let i=0;i<6;i++){let a=vs[i],b=vs[(i+1)%6],y0=a[1],dy=b[1]-a[1],m0=a[1]/2+a[2],dm=b[1]/2+b[2]-m0,g0=m0*(1-m0),g1=dm*(1-2*m0),g2=-dm*dm;for(let t of roots(-dy*g2,-2*y0*g2,dy*g0-y0*g1)){if(t>0&&t<1)vals.push(mom(a.map((x,j)=>x+t*(b[j]-x))))}}
    let M=range(vals.map(v=>v[0])),W=range(vals.map(v=>v[1]));assert(inside(o[0],M)&&inside(o[1],W),"observed included");
    // Independent feasible grid: select minimum inverse-detection weight=1; vary other two.
    for(let fixed=0;fixed<3;fixed++){let oth=[0,1,2].filter(j=>j!==fixed);for(let i=0;i<=10;i++)for(let j=0;j<=10;j++){let w=[1,1,1];w[oth[0]]=1+(K-1)*i/10;w[oth[1]]=1+(K-1)*j/10;let [m,v]=mom(norm(p.map((x,k)=>x*w[k])));assert(inside(m,M)&&inside(v,W),"grid outside bounds")}}
    // dense interpolation independently checks polygon boundary extrema
    for(let i=0;i<6;i++)for(let t=0;t<=20;t++){let a=vs[i],b=vs[(i+1)%6],q=a.map((x,j)=>x+t/20*(b[j]-x)),[m,w]=mom(q);assert(inside(m,M)&&inside(w,W),"edge outside bounds")}
    return {M,W}
  }
  function upperBandOrdinalBounds(lo,hi=lo){
    if(!(Number.isFinite(lo)&&Number.isFinite(hi)&&0<=lo&&lo<=hi&&hi<=1))throw Error("invalid upper mass");
    // top rank = 1; middle=0.5 and low=0. W undefined at pure endpoint mean.
    return {M:[lo,(1+hi)/2],W:lo===1?null:[lo/(1+lo),hi===0?.5:1],W_endpoint_limit:lo===0||hi===1,conditional_top_bin_only:true};
  }
  let rows=[],summaries=[];
  for(let [source,all] of Object.entries(input.sources))for(let cut of cuts)for(let h of hs){
    let cohort=all.filter(r=>r.counts.every(a=>sum(a)>=cut)&&r.effort.every(a=>a.length===3&&a.every(x=>x>0)));
    let rr=cohort.map(r=>{let ps=r.counts.map((a,i)=>norm(a.map((x,j)=>(x+h)/r.effort[i][j]))),[a,b]=ps,obs=ps.map(mom),rat=b.map((x,j)=>x/a[j]),km=Math.sqrt(Math.max(...rat)/Math.min(...rat)),witness=norm(a.map((x,j)=>Math.sqrt(x*b[j])));for(let p of ps){let d=p.map((x,j)=>x/witness[j]),back=norm(witness.map((x,j)=>x*d[j]));assert(Math.abs(Math.max(...d)/Math.min(...d)-km)<1e-8,"shared profile witness");assert(back.every((x,j)=>Math.abs(x-p[j])<1e-12),"witness observation")}
      let top=ps.map((p,i)=>{let v=upperBandOrdinalBounds(p[2]);assert(inside(obs[i][0],v.M)&&inside(obs[i][1],v.W),"two band containment");for(let j=0;j<=20;j++){let y=(1-p[2])*(j/20),q=[1-p[2]-y,y,p[2]],m=q[1]/2+q[2],w=1-y/(4*m*(1-m));assert(inside(m,v.M)&&inside(w,v.W),"two band grid")};return v});
      let prev=null,scenarios=ks.map(K=>{let A=bounds(a,K),B=bounds(b,K),diff={M:[B.M[0]-A.M[1],B.M[1]-A.M[0]],W:[B.W[0]-A.W[1],B.W[1]-A.W[0]]};if(prev)for(let label of ["M","W"]){assert(inside(prev.A[label][0],A[label])&&inside(prev.A[label][1],A[label])&&inside(prev.B[label][0],B[label])&&inside(prev.B[label][1],B[label]),"nonmonotone K")};prev={A,B};let incompatible=K<km-tol;for(let k of ["M","W"])if(diff[k][0]>tol||diff[k][1]<-tol)assert(incompatible,"shared profile but disjoint moments");return {K,A,B,diff,incompatible}});
      return {source,cut,h,species:r.species,counts:r.counts,effort:r.effort,p:ps,observed:obs,Kmin:km,topBand:top,scenarios};
    });
    let n=rr.length;rows.push(...rr);summaries.push({source,cut,h,n,observed_mean_delta:n?[mean(rr.map(r=>r.observed[1][0]-r.observed[0][0])),mean(rr.map(r=>r.observed[1][1]-r.observed[0][1]))]:null,median_Kmin:n?rr.map(x=>x.Kmin).sort((a,b)=>a-b).filter((_,i)=>i===Math.floor((n-1)/2)||i===Math.floor(n/2)).reduce((s,x,_,a)=>s+x/a.length,0):null,mean_two_band_W_span:n?mean(rr.flatMap(r=>r.topBand.map(x=>x.W[1]-x.W[0]))):null,byK:ks.map((K,j)=>{let a=rr.map(r=>r.scenarios[j]),sign=k=>[a.filter(x=>x.diff[k][0]>tol).length,a.filter(x=>x.diff[k][1]<-tol).length];return {K,incompatible:a.filter(x=>x.incompatible).length,Mposneg:sign("M"),Wposneg:sign("W"),mean_interval_W_span:n?mean(a.flatMap(x=>[x.A.W[1]-x.A.W[0],x.B.W[1]-x.B.W[0]])):null}})});
  }
  assert(upperBandOrdinalBounds(1).W===null&&upperBandOrdinalBounds(0).W[1]===.5,"edge definition");
  return {version:"VP1",source_blob:"4e8c285b8096d7979e71763f138b88efdc56d35d",units:"ordinal three-layer allocation; hypothetical independent detection bound, not sampling CI",checks,maxErr,rows,summaries};
}
if(require.main===module){const fs=require('node:fs');const crypto=require('node:crypto');const raw=fs.readFileSync(process.argv[2]);const sha=crypto.createHash('sha1').update(Buffer.from('blob '+raw.length+'\0')).update(raw).digest('hex');if(sha!=='4e8c285b8096d7979e71763f138b88efdc56d35d')throw Error('source blob mismatch');fs.writeFileSync(process.argv[3],JSON.stringify(vp1(JSON.parse(raw))));}
module.exports=vp1;
