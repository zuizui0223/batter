function render(d){
const c={ink:"#202D35",muted:"#5C6870",grid:"#D5DDE1",teal:"#137F79",blue:"#406F9E",ochre:"#C68B3C",grey:"#9CA9B0",red:"#B7645B",pale:"#EDF3F3"};
const esc=s=>String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;");
const txt=(x,y,s,opt={})=>'<text x="'+x+'" y="'+y+'" font-size="'+(opt.size||16)+'" fill="'+(opt.fill||c.ink)+'" font-weight="'+(opt.bold?700:400)+'" text-anchor="'+(opt.anchor||"start")+'">'+esc(s)+'</text>';
const rect=(x,y,w,h,color,stroke="none")=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" fill="'+color+'" stroke="'+stroke+'"/>';
const line=(x1,y1,x2,y2,color=c.grid,dash="")=>'<line x1="'+x1+'" y1="'+y1+'" x2="'+x2+'" y2="'+y2+'" stroke="'+color+'" stroke-width="1.5" '+(dash?'stroke-dasharray="'+dash+'"':'')+'/>';
const circ=(x,y,r,color)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+color+'" stroke="white" stroke-width="1.2"/>';
const panel=(x,y,a,title,sub="")=>txt(x,y,a,{bold:true,size:22})+txt(x+30,y,title,{bold:true,size:18})+(sub?txt(x+30,y+23,sub,{size:13,fill:c.muted}):"");
const legend=(x,y,items)=>items.map((it,i)=>rect(x+i*it[2],y-11,12,12,it[1])+txt(x+19+i*it[2],y,it[0],{size:13})).join("");
const wrap=(width,height,title,body)=>'<svg xmlns="http://www.w3.org/2000/svg" width="'+width+'" height="'+height+'" viewBox="0 0 '+width+' '+height+'" role="img"><title>'+esc(title)+'</title><rect width="100%" height="100%" fill="#FFFFFF"/><g font-family="Arial, Helvetica, sans-serif">'+txt(35,32,title,{bold:true,size:23})+body+'</g></svg>';
function axes(x,y,w,h,max,ticks){
return ticks.map(v=>line(x,y+h-h*v/max,x+w,y+h-h*v/max)+txt(x-10,y+h-h*v/max+4,v.toFixed(2),{size:12,anchor:"end",fill:c.muted})).join("")+line(x,y+h,x+w,y+h,c.ink);
}
function linesPanel(x,y,w,h,dat,ref,refLabel,max=.85){
 let body=axes(x,y,w,h,max,[0,.2,.4,.6,.8]);
 const X=i=>x+42+i*(w-84)/3,Y=v=>y+h-h*v/max;
 body+=line(x,Y(ref),x+w,Y(ref),c.grey,"5 4")+txt(x+w-2,Y(ref)-6,refLabel,{size:12,anchor:"end",fill:c.muted});
 for(const [vals,col] of [[dat.baseline,c.blue],[dat.digit,c.teal]]){for(let i=0;i<3;i++)body+=line(X(i),Y(vals[i]),X(i+1),Y(vals[i+1]),col);vals.forEach((v,i)=>body+=circ(X(i),Y(v),5.3,col))}
 dat.width.forEach((v,i)=>body+=txt(X(i),y+h+18,String(v),{anchor:"middle",size:13}));body+=txt(x+w/2,y+h+38,"Fixed latent SD",{size:13,anchor:"middle",fill:c.muted});
 return body;
}
let f3=panel(35,76,"A","Held-family label prediction","61 species, 12 families; mean dated covariance");
f3+=panel(595,76,"B","Within-family orientation","54 dependent pairs, 3 mixed-label families");
f3+=linesPanel(95,125,440,235,d.broad,d.broad.prevalence,"Training prevalence");
f3+=linesPanel(655,125,440,235,d.within,d.within.uniform,"Uniform orientation");
f3+=rect(104,414,13,13,c.blue)+txt(125,425,"Size + phylogeny",{size:13})+rect(270,414,13,13,c.teal)+txt(291,425,"+ both digit axes",{size:13})+txt(655,425,"Lower loss is better; distinct classification endpoints.",{size:13,fill:c.muted});
f3+=panel(35,474,"C","Latent allocation variance","Separate working REML models; excludes sampling variance");
f3+=panel(595,474,"D","Held-forest record allocation","Forest-equal Bernoulli loss");
const cols=[c.teal,c.blue,c.grey,c.ochre],vn=["Phylogeny","Species","Forest","Species × forest"];
for(let i=0;i<d.variance.length;i++){const q=d.variance[i];const y=522+i*72;f3+=txt(46,y,q.label,{size:14});let s=0;q.values.forEach((v,j)=>{const x=46+s*4.9;f3+=rect(x,y+10,v*4.9,27,cols[j]);if(v>=8)f3+=txt(x+v*4.9/2,y+29,v.toFixed(1),{size:12,anchor:"middle",fill:"white",bold:true});s+=v})}
for(let i=0;i<4;i++){let x=46+(i%2)*245,y=678+Math.floor(i/2)*24;f3+=rect(x,y-11,12,12,cols[i])+txt(x+18,y,vn[i],{size:13})}
const xb=815,wb=275;
d.transfer.forEach((q,i)=>{let y=522+i*61;f3+=txt(605,y+12,q.label,{size:13});f3+=rect(xb,y,wb*q.common/.8,13,c.grey)+rect(xb,y+17,wb*q.phy/.8,13,c.teal);f3+=txt(xb+wb*q.common/.8-5,y+11,q.common.toFixed(3),{size:11,anchor:"end",fill:c.ink})+txt(xb+wb*q.phy/.8-5,y+28,q.phy.toFixed(3),{size:11,anchor:"end",fill:"white"})});
f3+=rect(605,721,12,12,c.grey)+txt(623,732,"Common",{size:13})+rect(715,721,12,12,c.teal)+txt(733,732,"Phylogeny",{size:13})+txt(35,780,"Source: E16–E19. Flight-space labels and surveyed layer records are different responses.",{size:13,fill:c.muted});
const fig3=wrap(1140,800,"Functional-space association and recorded vertical allocation",f3);
let f4=panel(35,76,"A","Observed forest differences versus conditioned count references","Mean absolute difference in species TV; reference quantiles, not confidence intervals");
const gx=266,gw=795,ym=.24;const xx=v=>gx+gw*v/ym;
for(let v of [0,.05,.10,.15,.20]){f4+=line(xx(v),120,xx(v),378)+txt(xx(v),399,v.toFixed(2),{anchor:"middle",size:12,fill:c.muted})}
for(let t=0;t<2;t++){const a=d.nullDifference[t];let y=139+t*125;f4+=txt(45,y+27,"Minimum "+a.min+" records",{bold:true,size:14});f4+=line(xx(a.observed),y-11,xx(a.observed),y+95,c.teal,"5 4")+txt(xx(a.observed),y-16,"Obs "+a.observed.toFixed(3),{anchor:"middle",size:12,fill:c.teal});["Binomial","Dispersion 0.05","Dispersion 0.15"].forEach((name,i)=>{let yy=y+25*i;f4+=txt(gx-14,yy+4,name,{anchor:"end",size:12})+line(xx(a.lo[i]),yy,xx(a.hi[i]),yy,c.blue)+line(xx(a.lo[i]),yy-5,xx(a.lo[i]),yy+5,c.blue)+line(xx(a.hi[i]),yy-5,xx(a.hi[i]),yy+5,c.blue)+circ(xx(a.mean[i]),yy,5,c.blue)})}
f4+=panel(35,443,"B","Cancellation is not stabilisation","Capture minimum five records; fraction of absolute component sum");
f4+=panel(595,443,"C","Shared-species allocation differs more","Species TV component magnitudes");
function grouped(x,y,w,h,names,sets,max){
 let b=axes(x,y,w,h,max,[0,max/4,max/2,max*3/4,max]),group=w/names.length,bw=group*.2;
 names.forEach((name,i)=>{const x0=x+i*group+(group-bw*3)/2;sets.forEach((q,j)=>{let v=q.v[i];b+=rect(x0+j*bw,y+h-h*v/max,bw-2,h*v/max,q.col)});let parts=name.split(" ");if(parts.length>1){b+=txt(x+i*group+group/2,y+h+18,parts[0],{size:12,anchor:"middle"})+txt(x+i*group+group/2,y+h+32,parts.slice(1).join(" "),{size:12,anchor:"middle"})}else b+=txt(x+i*group+group/2,y+h+18,name,{size:12,anchor:"middle"})});return b
}
f4+=grouped(91,493,440,200,d.cancellation.names,[{v:d.cancellation.obs,col:c.teal},{v:d.cancellation.binomial,col:c.grey},{v:d.cancellation.over,col:c.blue}],.8);
f4+=grouped(650,493,445,200,d.components.names,[{v:d.components.obs,col:c.teal},{v:d.components.binomial,col:c.grey},{v:d.components.over,col:c.blue}],.24);
f4+=rect(92,746,12,12,c.teal)+txt(110,756,"Observed",{size:13})+rect(210,746,12,12,c.grey)+txt(228,756,"Binomial reference",{size:13})+rect(405,746,12,12,c.blue)+txt(423,756,"Dispersion 0.15 reference",{size:13});
f4+=txt(35,795,"Source: E21–E22. All simulated tables preserve observed species and panel upper-count margins.",{size:13,fill:c.muted});
const fig4=wrap(1140,815,"Forest-specific differentiation exceeds the additive allocation reference",f4);
let s5=panel(35,76,"A","Canopy associations depend on allocation assumptions","Spearman correlations over 619 supported model cells");
function mix(v){let t=Math.abs(v),a=v<0?[64,111,158]:[198,139,60];return "#"+a.map(x=>Math.round(255*(1-t)+x*t).toString(16).padStart(2,"0")).join("")}
let xh=230,yh=129,cw=210,ch=43;
d.mapCorr.models.forEach((m,i)=>s5+=txt(xh+i*cw+cw/2,yh-10,m,{size:14,anchor:"middle",bold:true}));
d.mapCorr.names.forEach((n,i)=>{s5+=txt(xh-12,yh+i*ch+26,n,{anchor:"end",size:14});d.mapCorr.values[i].forEach((v,j)=>{s5+=rect(xh+j*cw,yh+i*ch,cw-2,ch-2,mix(v))+txt(xh+j*cw+cw/2,yh+i*ch+27,(v>0?"+":"")+v.toFixed(3),{size:15,bold:true,anchor:"middle",fill:Math.abs(v)>.62?"white":c.ink})})});
s5+=panel(35,400,"B","Adjacent-cell difference components","REML canopy scenario; 958 edges");
s5+=panel(595,400,"C","Stronger community references","MAE in one-forest / five jointly held");
d.mapShares.names.forEach((n,i)=>{let y=452+i*47;s5+=txt(48,y,n,{size:13});let p=0;d.mapShares.values[i].forEach((v,j)=>{let w=4.8*v,x=48+p*4.8;s5+=rect(x,y+6,w,20,[c.teal,c.blue,c.ochre][j]);if(v>9)s5+=txt(x+w/2,y+21,v.toFixed(0)+"%",{size:11,anchor:"middle",bold:true,fill:"white"});p+=v})});
for(let [i,n] of ["Membership","Horizontal weights","Allocation"].entries()){let x=48+i*160;s5+=rect(x,700,12,12,[c.teal,c.blue,c.ochre][i])+txt(x+18,710,n,{size:12})}
const bx=810,bwidth=280;
d.downstream.names.forEach((n,i)=>{let y=444+i*40;s5+=txt(604,y+13,n,{size:12});for(let [j,v] of [d.downstream.one[i],d.downstream.block[i]].entries()){let w=bwidth*v/.5;s5+=rect(bx,y+j*13,w,11,[c.blue,c.teal][j])+txt(bx+w+4,y+j*13+10,v.toFixed(3),{size:10})}});
s5+=rect(604,737,12,12,c.blue)+txt(622,747,"One forest",{size:13})+rect(750,737,12,12,c.teal)+txt(768,747,"Five jointly",{size:13});
s5+=txt(35,791,"Source: E23–E25. These are scenario-derived patterns, not measured FD hotspots or calibrated occupancy.",{size:13,fill:c.muted});
return {"fig3_functional_vertical_v0.4.svg":fig3,"fig4_context_null_v0.4.svg":fig4,"figS5_atlas_support_v0.4.svg":wrap(1140,815,"Conditional vertical diversity: geography and calibration",s5)};
}
const fs=require("node:fs"); const path=require("node:path");
const data=JSON.parse(fs.readFileSync(path.join(__dirname,"figure_inputs_v0.4.json"),"utf8"));
for(const [name,svg] of Object.entries(render(data)))fs.writeFileSync(path.join(__dirname,"figures",name),svg+"\n");
