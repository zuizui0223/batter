function analyze(){
const nights=[["09/08",24,12],["09/09",43,13],["09/10",20,13],["09/11",7,4],["09/12",3,2],["09/15",19,3],["09/16",47,21],["09/17",27,9],["09/18",56,0],["09/19",24,1],["09/22",13,1],["09/23",17,1],["09/24",22,0],["09/25",20,0],["10/06",15,5],["10/07",16,3],["10/08",243,232],["10/09",107,49],["10/13",32,10],["10/14",29,4]];
const cells=[["near","straight",153,114],["near","curved",116,29],["near","erratic",15,7],["middle","straight",22,122],["middle","curved",45,78],["middle","erratic",9,33],["far","straight",5,0],["far","curved",11,11],["far","erratic",7,7]];
const sum=(a)=>a.reduce((s,x)=>s+x,0), avg=a=>sum(a)/a.length;
let checks=0,maxerror=0;function check(a,b){let e=Math.abs(a-b);maxerror=Math.max(maxerror,e);if(e>1e-10)throw Error("audit discrepancy "+e);checks++}
const N=sum(nights.map(r=>r[1])),Y=sum(nights.map(r=>r[2]));check(N,784);check(Y,383);check(sum(cells.map(r=>r[2]+r[3])),N);check(sum(cells.map(r=>r[2])),Y);
for(const [dist,tot,y] of [["near",434,284],["middle",309,76],["far",41,23]]){const rs=cells.filter(x=>x[0]===dist);check(sum(rs.map(x=>x[2]+x[3])),tot);check(sum(rs.map(x=>x[2])),y)}
const night_mean=avg(nights.map(r=>r[2]/r[1])),pooled=Y/N;
const ce=(y,n,p)=>-(y*Math.log(p)+(n-y)*Math.log1p(-p))/n;
const folds=nights.map(([night,n,y],i)=>{let train=nights.filter((_,j)=>j!==i),p=(Y-y)/(N-n),q=(night_mean*nights.length-y/n)/(nights.length-1);check(p,sum(train.map(x=>x[2]))/sum(train.map(x=>x[1])));check(q,avg(train.map(x=>x[2]/x[1])));let l=ce(y,n,p),m=ce(y,n,q);check(l,-y/n*Math.log(p)-(1-y/n)*Math.log(1-p));check(m,-y/n*Math.log(q)-(1-y/n)*Math.log(1-q));return {night,n,y,rate:y/n,train_pooled:p,train_equal_night:q,loss_pooled:l,loss_equal_night:m}});
const contrasts=["near","middle","far"].map(d=>{const s=cells.find(x=>x[0]===d&&x[1]==="straight"),c=cells.find(x=>x[0]===d&&x[1]==="curved");const a=c[2],b=c[3],cc=s[2],dd=s[3],n=a+b+cc+dd;let rd=a/(a+b)-cc/(cc+dd);check(rd,(a*dd-b*cc)/((a+b)*(cc+dd)));return {distance:d,straight_n:cc+dd,curved_n:a+b,straight_rate:cc/(cc+dd),curved_rate:a/(a+b),risk_difference:rd,odds_ratio:a*dd/(b*cc),mh_num:a*dd/n,mh_den:b*cc/n}});
const mh=rs=>sum(rs.map(r=>r.mh_num))/sum(rs.map(r=>r.mh_den));
const peak=folds.find(r=>r.night==="10/08");
return {source:"Gorresen et al. 2017 DOI 10.1002/ece3.3196 Tables 1 & 2, published aggregate data only",nights,cells,N,Y,pooled,night_mean,night_range:[Math.min(...folds.map(r=>r.rate)),Math.max(...folds.map(r=>r.rate))],leave_night_out_pooled_range:[Math.min(...folds.map(r=>r.train_pooled)),Math.max(...folds.map(r=>r.train_pooled))],peak:{visual_share:peak.n/N,matched_share:peak.y/Y,pooled_without:peak.train_pooled},loss:{equal_night:{pooled:avg(folds.map(r=>r.loss_pooled)),equal_night:avg(folds.map(r=>r.loss_equal_night))},event_weighted:{pooled:sum(folds.map(r=>r.n*r.loss_pooled))/N,equal_night:sum(folds.map(r=>r.n*r.loss_equal_night))/N}},contrasts,mh_near_middle:mh(contrasts.slice(0,2)),mh_all:mh(contrasts),folds,audit:{checks,maxerror},decision:"EXPLORATORY_PUBLISHED_AGGREGATE_OBSERVATION_HETEROGENEITY_NO_HEIGHT_CALIBRATION"}
}
console.log(JSON.stringify(analyze(),null,2));
