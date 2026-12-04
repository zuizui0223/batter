function analyze(data){
 const mean=a=>a.reduce((s,x)=>s+x,0)/a.length, sum=a=>a.reduce((s,x)=>s+x,0), unique=a=>[...new Set(a)],night=r=>r.plot+":"+r.date;
 const roster=new Set(["Hipposideros orbiculus","Rhinolophus sedulus","A1 bat call","B1 bat call","C1 bat call","thermal bat detection"]);
 let checks=0, maxgrad=0;
 const ck=(b,m)=>{if(!b)throw Error(m);checks++};
 ck(data.length===109,"event count");ck(unique(data.map(x=>x.plot+":"+x.thermal_id)).length===109,"thermal uniqueness");ck(unique(data.map(x=>x.tag_id)).length===109,"tag uniqueness");
 for(const x of data){ck(x.duration>0&&Number.isFinite(x.duration)&&roster.has(x.label)&&/^\d{4}-\d{2}-\d{2}$/.test(x.date),"admission");}
 const records=data.map(x=>({...x,y:Number(x.label!=="thermal bat detection"),logd:Math.log(x.duration)}));
 ck(sum(records.map(x=>x.y))===94,"matches");
 const groups=(a,k)=>unique(a.map(k)).sort().map(id=>({id,rows:a.filter(x=>k(x)===id)}));
 const summary=a=>{const d=a.map(x=>x.duration).sort((a,b)=>a-b);return {n:a.length,match:sum(a.map(x=>x.y)),rate:mean(a.map(x=>x.y)),median_duration:(d[Math.floor((a.length-1)/2)]+d[Math.floor(a.length/2)])/2}};
 const desc={all:summary(records),by_plot:groups(records,x=>x.plot).map(g=>({id:g.id,...summary(g.rows)})),by_night:groups(records,night).map(g=>({id:g.id,...summary(g.rows)})),by_duration:groups(records,x=>x.duration<=5?"1_<=5":x.duration<=15?"2_>5_to_15":"3_>15").map(g=>({id:g.id,...summary(g.rows)})),by_outcome:groups(records,x=>x.y).map(g=>({id:g.id,...summary(g.rows)})),multiple_individual_events:records.filter(x=>x.individuals>1).length};
 desc.equal_night=mean(desc.by_night.map(g=>g.rate));desc.equal_plot=mean(desc.by_plot.map(g=>g.rate));
 const sigmoid=z=>z>=0?1/(1+Math.exp(-z)):Math.exp(z)/(1+Math.exp(z)),loss=(y,p)=>-y*Math.log(Math.max(p,1e-15))-(1-y)*Math.log(Math.max(1-p,1e-15));
 function weights(a,eq){return eq?a.map(x=>1/groups(a,night).length/a.filter(y=>night(y)===night(x)).length):a.map(()=>1/a.length)}
 function fit(a,pen,eq){
  const w=weights(a,eq),mu=sum(a.map((x,i)=>x.logd*w[i])),sd=Math.sqrt(sum(a.map((x,i)=>(x.logd-mu)**2*w[i]))),p0=sum(a.map((x,i)=>x.y*w[i]));
  ck(Math.abs(sum(w)-1)<1e-10,"weight normalization"); if(!(sd>0&&p0>0&&p0<1))return null;
  const xx=a.map(x=>(x.logd-mu)/sd);let b0=Math.log(p0/(1-p0)),b1=0;
  function deriv(b0,b1){let g0=0,g1=pen*b1,h00=0,h01=0,h11=pen;for(let i=0;i<a.length;i++){let p=sigmoid(b0+b1*xx[i]),v=w[i]*p*(1-p),e=w[i]*(p-a[i].y);g0+=e;g1+=e*xx[i];h00+=v;h01+=v*xx[i];h11+=v*xx[i]**2;}return [g0,g1,h00,h01,h11]}
  for(let j=0;j<60;j++){let [g0,g1,h00,h01,h11]=deriv(b0,b1);if(Math.max(Math.abs(g0),Math.abs(g1))<1e-11)break;let det=h00*h11-h01*h01;b0-=(h11*g0-h01*g1)/det;b1-=(h00*g1-h01*g0)/det;}
  const [g0,g1]=deriv(b0,b1),err=Math.max(Math.abs(g0),Math.abs(g1));maxgrad=Math.max(maxgrad,err);ck(err<1e-8,"stationarity");return {p0,b0,b1,mu,sd,gradient:err};
 }
 function score(a,hold,pen,eq,drop){let rr=drop?a.filter(x=>x.individuals===1):a;let folds=[];for(const g of groups(rr,hold)){let tr=rr.filter(x=>hold(x)!==g.id),f=fit(tr,pen,eq);if(!f){folds.push({id:g.id,stop:true});continue;}
 const w=weights(g.rows,eq),ln=sum(g.rows.map((x,i)=>w[i]*loss(x.y,f.p0))),ld=sum(g.rows.map((x,i)=>w[i]*loss(x.y,sigmoid(f.b0+f.b1*(x.logd-f.mu)/f.sd))));
 folds.push({id:g.id,n:g.rows.length,match:sum(g.rows.map(x=>x.y)),N:ln,D:ld,gain:ln-ld,slope:f.b1,fit:f});}
 let ff=folds.filter(x=>!x.stop);return {folds,N:mean(ff.map(x=>x.N)),D:mean(ff.map(x=>x.D)),gain:mean(ff.map(x=>x.gain)),positive:ff.filter(x=>x.gain>0).length,n:ff.length};}
 const settings=[{name:"primary",pen:.05,eq:true,drop:false},{name:"event_weighted_training_and_within_fold",pen:.05,eq:false,drop:false},{name:"ridge01",pen:.01,eq:true,drop:false},{name:"ridge20",pen:.2,eq:true,drop:false},{name:"single_individual",pen:.05,eq:true,drop:true}];
 const results=settings.map(s=>({...s,held_plot:score(records,x=>x.plot,s.pen,s.eq,s.drop),held_night:score(records,night,s.pen,s.eq,s.drop)}));
 return {desc,results,audit:{checks,maxgrad},note:"Exploratory mixed-taxon thermal-event denominator; no species/height or morphology calibration."};
}
const {data}=require('./B33A_THERMAL_EVENT_INPUT.json');
console.log(JSON.stringify(analyze(data),null,2));
