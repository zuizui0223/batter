function fitAll(s){
const avg=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:null,uniq=a=>[...new Set(a)],dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), norm=a=>Math.sqrt(dot(a,a)), maxabs=a=>Math.max(...a.map(Math.abs)), clamp=(x,a,b)=>Math.max(a,Math.min(b,x)), gen=x=>x.split("_")[0],sgn=x=>Math.abs(x)<1e-12?0:Math.sign(x), lambda=.1;
let audit={panels:0,dpCalls:0,neutralChecks:0,maxNeutralLogZError:0,maxExpectedTotalError:0,finiteDiffChecks:0,maxGradientError:0,fitCount:0,maxGradient:0,maxIterations:0,bruteForceChecks:0,maxBruteError:0};
const logfac=[0];function lc(n,k){if(k<0||k>n)return -Infinity;while(logfac.length<=n)logfac.push(logfac[logfac.length-1]+Math.log(logfac.length));return logfac[n]-logfac[k]-logfac[n-k]}
function base(p){const N=p.rows.reduce((s,r)=>s+r.n,0),U=p.rows.reduce((s,r)=>s+r.k,0),flip=U>N/2,K=flip?N-U:U,sign=flip?-1:1,n=p.rows.map(r=>r.n),k=p.rows.map(r=>flip?r.n-r.k:r.k);if(K<=0||p.rows.length<2)throw Error("uninformative");let comb=n.map(n=>Float64Array.from({length:Math.min(n,K)+1},(_,j)=>lc(n,j)));return {...p,N,U,K,flip,sign,n,k,comb,logcomb:k.reduce((s,j,i)=>s+lc(n[i],j),0)}}
function dp(p,eta,mom=true){
 audit.dpCalls++;let {K,N,n,k,sign,comb}=p,J=n.length;
 let es=eta.map(x=>x*sign);let mean=avg(es);es=es.map(x=>x-mean);
 let terms=comb.map((c,i)=>Float64Array.from(c,(x,j)=>x+j*es[i]));
 let d=[new Float64Array(K+1).fill(-Infinity)],bounds=[[0,0]];d[0][0]=0;let used=0;
 for(let i=0;i<J;i++){let [pl,ph]=bounds[i],prev=d[i],cur=new Float64Array(K+1).fill(-Infinity);used+=n[i];let lo=Math.max(0,K-(N-used)),hi=Math.min(K,used);bounds.push([lo,hi]);
 for(let t=lo;t<=hi;t++){let a=Math.max(0,t-ph),b=Math.min(n[i],K,t-pl),mx=-Infinity;for(let j=a;j<=b;j++){let v=prev[t-j]+terms[i][j];if(v>mx)mx=v}if(mx===-Infinity)continue;let sum=0;for(let j=a;j<=b;j++)sum+=Math.exp(prev[t-j]+terms[i][j]-mx);cur[t]=mx+Math.log(sum)}d.push(cur)}
 let z=d[J][K],nll=z-dot(k,es)-p.logcomb;if(!Number.isFinite(nll)||nll< -1e-8)throw Error("bad nll");
 if(!mom)return {nll,logZ:z};
 let adj=new Float64Array(K+1);adj[K]=1;let E=Array(J).fill(0);
 for(let i=J-1;i>=0;i--){let prev=d[i],cur=d[i+1],na=new Float64Array(K+1),[pl,ph]=bounds[i],[lo,hi]=bounds[i+1];for(let t=lo;t<=hi;t++){if(adj[t]===0)continue;let a=Math.max(0,t-ph),b=Math.min(n[i],K,t-pl);for(let j=a;j<=b;j++){let w=adj[t]*Math.exp(prev[t-j]+terms[i][j]-cur[t]);na[t-j]+=w;E[i]+=j*w}}adj=na}
 let expected=E.map((x,i)=>p.flip?n[i]-x:x);
 audit.maxExpectedTotalError=Math.max(audit.maxExpectedTotalError,Math.abs(expected.reduce((a,b)=>a+b,0)-p.U));
 return {nll,logZ:z,expected,grad:E.map((x,i)=>sign*(x-k[i]))};
}
function prepare(panels,cols,sc=null){let ps=panels.map(p=>({...p,xx:p.rows.map(r=>cols.map(j=>r.x[j]))}));for(let p of ps){let m=cols.map((_,j)=>avg(p.xx.map(x=>x[j])));p.xx=p.xx.map(x=>x.map((v,j)=>v-m[j]))}
 if(!sc){let f=uniq(ps.map(p=>p.forest));sc=cols.map((_,j)=>Math.sqrt(avg(f.map(k=>avg(ps.filter(p=>p.forest===k).map(p=>avg(p.xx.map(x=>x[j]**2)))))))||1)}
 return {sc,panels:ps.map(p=>({...p,xx:p.xx.map(x=>x.map((v,j)=>v/sc[j]))}))};
}
function optim(train,d){let f=uniq(train.map(p=>p.forest)),w=train.map(p=>1/f.length/train.filter(q=>q.forest===p.forest).length/p.N);
 function obj(b){let v=lambda/2*dot(b,b),g=b.map(x=>lambda*x);for(let i=0;i<train.length;i++){let p=train[i],a=dp(p,p.xx.map(x=>dot(x,b)));v+=w[i]*a.nll;for(let j=0;j<d;j++)for(let k=0;k<p.rows.length;k++)g[j]+=w[i]*a.grad[k]*p.xx[k][j]}return {v,g}}
 let b=Array(d).fill(0),a=obj(b),I=()=>Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>+(i===j))),H=I(),iter=0;
 // Deterministic gradient check at nonzero vector once per supported cohort/model family.
 if(audit.finiteDiffChecks<9){let v=Array.from({length:d},(_,j)=>.2*(j+1)),q=obj(v);for(let j=0;j<d;j++){let h=1e-5,up=v.slice(),dn=v.slice();up[j]+=h;dn[j]-=h;let err=Math.abs((obj(up).v-obj(dn).v)/(2*h)-q.g[j]);audit.maxGradientError=Math.max(audit.maxGradientError,err);audit.finiteDiffChecks++;if(err>1e-6)throw Error("gradient check")}}
 while(maxabs(a.g)>1e-8&&iter<100){let p=H.map(row=>-dot(row,a.g));if(dot(p,a.g)>=0){H=I();p=a.g.map(x=>-x)}let step=1,z=null,c=null;for(let i=0;i<40;i++){c=b.map((x,j)=>x+step*p[j]);z=obj(c);if(z.v<=a.v+1e-4*step*dot(a.g,p)+1e-13)break;step*=.5;z=null}if(!z)throw Error("line search");let ss=c.map((x,j)=>x-b[j]),yy=z.g.map((x,j)=>x-a.g[j]),sy=dot(ss,yy);if(sy>1e-16){let Hy=H.map(row=>dot(row,yy)),yHy=dot(yy,Hy);H=H.map((row,i)=>row.map((v,j)=>v+(1+yHy/sy)*ss[i]*ss[j]/sy-(ss[i]*Hy[j]+Hy[i]*ss[j])/sy))}else H=I();b=c;a=z;iter++}
 audit.fitCount++;audit.maxGradient=Math.max(audit.maxGradient,maxabs(a.g));audit.maxIterations=Math.max(audit.maxIterations,iter);if(maxabs(a.g)>1e-6)throw Error("optimizer failed "+JSON.stringify({b,a,iter}));return {beta:b,objective:a.v,gradient:a.g,iterations:iter};
}
function check(p){let a=dp(p,p.rows.map(()=>0));let err=Math.abs(a.logZ-lc(p.N,p.K));audit.neutralChecks++;audit.maxNeutralLogZError=Math.max(audit.maxNeutralLogZError,err,...a.expected.map((v,i)=>Math.abs(v-p.U*p.n[i]/p.N)));if(err>1e-7)throw Error("neutral closure");if(p.rows.length===2){let eta=[.3,-.2],d=dp(p,eta),v=[];let m=avg(eta.map(x=>p.sign*x));let es=eta.map(x=>p.sign*x-m);for(let j=Math.max(0,p.K-p.n[1]);j<=Math.min(p.n[0],p.K);j++)v.push({j,w:lc(p.n[0],j)+lc(p.n[1],p.K-j)+j*es[0]+(p.K-j)*es[1]});let mx=Math.max(...v.map(x=>x.w)),Z=v.reduce((s,x)=>s+Math.exp(x.w-mx),0),E=v.reduce((s,x)=>s+x.j*Math.exp(x.w-mx),0)/Z;let er=Math.max(Math.abs(d.logZ-mx-Math.log(Z)),Math.abs(d.expected[0]-(p.flip?p.n[0]-E:E)));audit.maxBruteError=Math.max(audit.maxBruteError,er);audit.bruteForceChecks++;if(er>1e-7)throw Error("brute mismatch")}}
function score(p,eta){let a=dp(p,eta),ranks=[];for(let i=0;i<p.rows.length;i++)for(let j=i+1;j<p.rows.length;j++){let x=p.rows[i],y=p.rows[j],delta=Math.log((x.k+.5)/(x.n-x.k+.5))-Math.log((y.k+.5)/(y.n-y.k+.5));ranks.push((1+sgn(delta)*sgn(eta[i]-eta[j]))/2)}return {nll:a.nll/p.N,rank:avg(ranks),expected:a.expected,eta,observed:p.rows.map(x=>x.k),N:p.N,U:p.U,upperFractionMAE:avg(p.rows.map((x,i)=>Math.abs(a.expected[i]/x.n-x.k/x.n)))}}
let arms=[];
for(let a of s.arms){if(!a.modes.forest.pass){arms.push({settings:a.settings,status:"support_stop"});continue}
 const all=new Map(a.panels.map(p=>[p.id,base(p)]));for(let p of all.values()){audit.panels++;check(p)}
 const mode=a.modes.forest,models={W:[0],D:[0,1],F:[0,2],B:[0,1,2]},pred=[],fits=[];
 for(let fold of mode.folds.filter(f=>f.ok)){let train=fold.trainPanels.map(q=>{let p=all.get(q.id);return base({...p,rows:p.rows.filter(x=>q.rows.includes(x.species))})}),test=fold.testPanels.map(q=>{let p=all.get(q.id);return base({...p,rows:p.rows.filter(x=>q.rows.includes(x.species))})});
 if(train.some(p=>p.forest===fold.forest))throw Error("held forest leakage");
 let scored=test.map(p=>({id:p.id,forest:p.forest,species:p.rows.map(r=>r.species),counts:p.rows.map(r=>({n:r.n,k:r.k,e:r.e})),scores:{N:score(p,p.rows.map(()=>0))}}));
 for(let [name,cols] of Object.entries(models)){let tr=prepare(train,cols),te=prepare(test,cols,tr.sc),fit=optim(tr.panels,cols.length);fits.push({forest:fold.forest,name,sc:tr.sc,...fit});for(let i=0;i<test.length;i++){let p=te.panels[i],eta=p.xx.map(x=>dot(x,fit.beta));scored[i].scores[name]=score(p,eta);}}
 pred.push(...scored);}
 let fs=uniq(pred.map(p=>p.forest)),names=["N",...Object.keys(models)],metrics=["nll","rank","upperFractionMAE"];
 let by=fs.map(f=>({forest:f,panels:pred.filter(p=>p.forest===f).length,models:Object.fromEntries(names.map(n=>[n,Object.fromEntries(metrics.map(m=>[m,avg(pred.filter(p=>p.forest===f).map(p=>p.scores[n][m]))]))]))}));
 let means=Object.fromEntries(names.map(n=>[n,Object.fromEntries(metrics.map(m=>[m,avg(by.map(x=>x.models[n][m]))]))]));
 let contrasts=Object.fromEntries([["N","W"],["N","D"],["N","F"],["N","B"],["W","D"],["W","F"],["W","B"],["F","B"],["D","B"]].map(([x,y])=>{let z=by.map(p=>p.models[x].nll-p.models[y].nll),gain=avg(z),wins=z.filter(v=>v>1e-12).length,loo=z.map((_,i)=>avg(z.filter((_,j)=>i!==j)));return [x+"_"+y,{gain,percent:100*gain/means[x].nll,wins,forests:z.length,minDelete:Math.min(...loo),rankGain:means[y].rank-means[x].rank,pass:gain>0&&wins>z.length/2&&loo.every(v=>v>0)}]}));
 arms.push({settings:a.settings,status:"scored",support:mode.scored,means,by,contrasts,pred,fits});}
 if(audit.maxExpectedTotalError>1e-7||audit.maxNeutralLogZError>1e-7)throw Error("numerical closure");
 return {audit,arms};
}
if(require.main===module){const fs=require('fs');console.log(JSON.stringify(fitAll(JSON.parse(fs.readFileSync(process.argv[2],'utf8')))));}
module.exports=fitAll;
