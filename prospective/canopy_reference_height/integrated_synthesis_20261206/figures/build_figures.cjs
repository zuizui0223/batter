// Reproduce from pinned repository objects: node prospective/canopy_reference_height/integrated_synthesis_20261206/figures/build_figures.cjs
const {execFileSync}=require('child_process'),{writeFileSync,mkdirSync}=require('fs'),crypto=require('crypto');
function extract(src){
 const [v6,a,v2,v3,v5,l,ext,v4]=src.map(JSON.parse);
 const mean=x=>x.reduce((s,v)=>s+v,0)/x.length,near=(x,y)=>{if(Math.abs(x-y)>1e-10)throw Error("source aggregation mismatch "+x+" "+y)};
 const p6=v6.results.primary, p2=v2.results.primary, p3=v3.results.primary, strict=v3.results.strict, f5=v5.results.primary, d1=l.results.primary.integral, x1=ext.results.primary;
 const obs=Object.entries(p6.by_forest).map(([forest,x])=>({forest,taxa:x.taxa,records:x.records,conditions:x.conditions,observed:x.observed,null_mean:x.null_mean,excess:x.excess,D:x.excess_contrast}));
 near(mean(obs.map(x=>x.D)),p6.summary.excess_contrast);
 const pairs=a.pairs.primary.details.map(x=>({a:x.a,b:x.b,n:x.n,switch:x.results.rate.switch,robust:["rate","raw","pseudo"].every(k=>x.results[k].switch),aD:x.results.rate.a.D,bD:x.results.rate.b.D}));
 const strictPairs=a.pairs.count10.details.map(x=>({a:x.a,b:x.b,n:x.n,aD:x.results.rate.a.D,bD:x.results.rate.b.D}));
 if(obs.length!==8||pairs.length!==12||pairs.filter(x=>x.switch).length!==5||pairs.filter(x=>x.robust).length!==4||strictPairs.length!==2)throw Error("VNV6 support");
 near(mean(p2.by_forest.map(x=>x.gain)),p2.gain);near(mean(x1.rows.map(x=>x.gain)),x1.gain);
 for(const x of [p3,strict]){near(mean(x.by_forest.map(z=>z.gain)),x.gain);near(mean(x.by_forest.map(z=>z.z_ce-z.u_ce)),x.z_ce-x.u_ce)}
 const domains=["skeletal","acoustic"];
 const fd=domains.map(domain=>{const x=f5.summary.integral[domain],dr=d1[domain].summary;for(let m of ["Z","U","S","F"])near(dr[m],x.predictive[m].crps);near(x.observed,v4.partA.integral.summary[domain].observed);const forests=d1[domain].by_forest.map(z=>({forest:z.forest,observed:z.observed,Z:z.Z,U:z.U,S:z.S,F:z.F,direct:z.direct_crps}));for(let m of ["Z","U","S","F","direct"])near(mean(forests.map(z=>z[m])),dr[m]);return {domain,observed:x.observed,fixed:x.latent.Z,mean_q:x.latent.FD_expected_q,scenario:x.latent.U_expected,shared:x.latent.S_expected,crps:Object.fromEntries(["Z","U","S","F","direct"].map(m=>[m,dr[m]])),coverage:{Z:x.predictive.Z.covered,U:x.predictive.U.covered},width:{Z:x.predictive.Z.width,U:x.predictive.U.width},forests}});
 let sens=Object.entries(v5.results).flatMap(([scenario,rs])=>Object.entries(rs.summary).flatMap(([transform,dm])=>domains.map(domain=>({scenario,transform,domain,gain:dm[domain].U_vs_Z_gain,positive:dm[domain].U_vs_Z_positive,forests:rs.forests}))));
 const contrast=v4.summaryB["0.5"];
 return {status:"FIGURE_DATA_EXACT_SAVED_RESULTS",scope:"No refit or new field data. Observed FD is conditional on archived captured taxa and effort. Predicted FD and unsampled support scenarios are not true-height measurements.",fig2:{obs,pairs,strictPairs,summary:p6.summary},fig3:{dyads:p2.by_forest.map(x=>({forest:x.f,tables:x.rows,z:x.z,u:x.u,gain:x.gain})),summary:{z:p2.z,u:p2.u,forests:p2.forests,dyads:p2.dyads,tables:p2.rows,taxa:p2.taxa,positive:p2.positive},external:x1.rows.map(x=>({pair:x.pair,z:x.z,u:x.u,gain:x.gain,records:x.n+x.m})),external_summary:{z:x1.z,u:x1.u,n:x1.n_pairs,positive:x1.positive},multistratum:[{design:"Forest",joint_z:p3.z,joint_u:p3.u,mean_z:p3.z_ce,mean_u:p3.u_ce,positive:p3.positive},{design:"Forest + genus",joint_z:strict.z,joint_u:strict.u,mean_z:strict.z_ce,mean_u:strict.u_ce,positive:strict.positive}],multistratum_forest:[...p3.by_forest.map(x=>({design:"Forest",forest:x.f,z:x.z,u:x.u,mean_z:x.z_ce,mean_u:x.u_ce})),...strict.by_forest.map(x=>({design:"Forest + genus",forest:x.f,z:x.z,u:x.u,mean_z:x.z_ce,mean_u:x.u_ce}))]},fig4:{fd,sensitivity:sens,gate:v5.gate,direct_gate:l.gate},supplement:{whole_height_counterexamples:[{domain:"skeletal",shared:contrast.shared_low.trait.skeletal,sorted:contrast.split_D3.trait.skeletal},{domain:"acoustic",shared:contrast.shared_low.trait.acoustic,sorted:contrast.split_PF.trait.acoustic}]},audit:"Source means, support counts, VNV4/VNV5 observed FD and VNV5/LIT1 score identity verified."}
}
function figures(data){
 const C={ink:"#202A33",muted:"#52616E",grid:"#DCE3E8",zero:"#83939D",sk:"#137F77",ac:"#B66B20",neg:"#6477AA",dark:"#294963",gray:"#A1ADB5",paper:"#FFFFFF"};
 const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
 const fmt=(x,n=2)=>Number(x).toFixed(n),mean=x=>x.reduce((a,b)=>a+b,0)/x.length;
 const names={Amana:"Amanã",Madre_Selva:"Madre Selva",RioDoce:"Rio Doce",Rio_Itaya:"Río Itaya",Pinkaiti:"Pinkaití",SaltoMorato:"Salto Morato",Paranapiacaba:"Paranapiacaba",Caparu:"Caparú",Dzibilchaltun:"Dzibilchaltún",Guacharacal:"Guacharacal",BDFFP:"BDFFP",Mocoa:"Mocoa",Paracou:"Paracou",Catuaba:"Catuaba"};
 const forest=s=>{let [a,b]=s.split("|");return (names[a]||a)+(b&&b!=="pooled"?" ("+b+")":"")};
 const pair=s=>s.split("|").map(a=>a.split("_")[0][0].toUpperCase()+". "+a.split("_").slice(1).join(" ")).join(" / ");
 const txt=(x,y,s,opt={})=>`<text x="${x}" y="${y}" font-size="${opt.size||16}" fill="${opt.color||C.ink}" text-anchor="${opt.anchor||"start"}" font-weight="${opt.bold?700:400}"${opt.italic?' font-style="italic"':""}>${esc(s)}</text>`;
 const line=(x,y,X,Y,col=C.grid,w=1,dash="")=>`<line x1="${x}" y1="${y}" x2="${X}" y2="${Y}" stroke="${col}" stroke-width="${w}"${dash?` stroke-dasharray="${dash}"`:""}/>`;
 const dot=(x,y,col,r=5,open=false)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${open?"white":col}" stroke="${col}" stroke-width="1.8"/>`;
 const rect=(x,y,w,h,col)=>`<rect x="${x}" y="${y}" width="${Math.max(0,w)}" height="${h}" fill="${col}"/>`;
 const scale=(a,b,x,y)=>v=>x+(v-a)/(b-a)*(y-x);
 function start(W,H,title,desc){return [`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img"><title>${esc(title)}</title><desc>${esc(desc)}</desc><rect width="${W}" height="${H}" fill="white"/><g font-family="Arial, Helvetica, sans-serif">`]}
 function end(a){return a.join("\n")+"\n</g></svg>\n"}
 function header(a,x,y,id,title){a.push(txt(x,y,id,{size:23,bold:true}),txt(x+32,y,title,{size:18,bold:true}))}
 function haxis(a,x0,x1,y0,y1,ticks,sc,form,label){for(let v of ticks){const x=sc(v);a.push(line(x,y0,x,y1,v===0?C.zero:C.grid,v===0?1.3:1),txt(x,y1+23,form(v),{anchor:"middle",size:14,color:C.muted}))}a.push(txt((x0+x1)/2,y1+48,label,{anchor:"middle",size:15}))}
 function legend(a,x,y,items){let xx=x;for(let [label,col,open] of items){a.push(dot(xx,y-5,col,5,open),txt(xx+12,y,label,{size:15}));xx+=label.length*7.8+43}}
 let a=start(1240,880,"Observed functional partition across forests","Panel a paired skeletal and peak-frequency excess FD across eight forests. Panel b all twelve matched-roster comparisons; panel c both strict comparisons.");
 header(a,24,36,"a","Observed partition on the common trait roster");
 header(a,650,36,"b","All matched-roster condition pairs");
 a.push(txt(56,62,"8 forests · 28 taxa · 4,352 captures",{size:15,color:C.muted}),txt(682,62,"12 condition pairs · 11 forest pairs",{size:15,color:C.muted}));
 legend(a,180,92,[["Skeletal",C.sk],["Peak frequency",C.ac]]);
 const scA=scale(-.06,.42,178,594),obs=data.fig2.obs.slice().sort((a,b)=>b.D-a.D);
 haxis(a,178,594,111,466,[-.05,0,.1,.2,.3,.4],scA,v=>fmt(100*v,0),"Excess between-layer FD (percentage points)");
 for(let [i,r] of obs.entries()){let y=133+i*42;a.push(txt(164,y+5,forest(r.forest),{anchor:"end",size:14}),line(scA(r.excess[0]),y-7,scA(r.excess[1]),y+7,C.gray,1.4),dot(scA(r.excess[0]),y-7,C.sk,5),dot(scA(r.excess[1]),y+7,C.ac,5))}
 const pairs=data.fig2.pairs.slice().sort((a,b)=>Number(b.robust)-Number(a.robust)||Math.abs(b.bD-b.aD)-Math.abs(a.bD-a.aD)),scB=scale(-.39,.45,918,1210);
 haxis(a,918,1210,96,603,[-.3,-.2,-.1,0,.1,.2,.3,.4],scB,v=>fmt(100*v,0),"Skeletal − peak-frequency excess (pp)");
 for(let [i,r] of pairs.entries()){let y=117+i*40,col=r.robust?C.dark:r.switch?C.neg:C.gray;a.push(txt(902,y-5,forest(r.a)+" → "+forest(r.b),{anchor:"end",size:12}),txt(902,y+10,`n = ${r.n}`,{anchor:"end",size:12,color:C.muted}),line(scB(r.aD),y-7,scB(r.bD),y+7,col,2),dot(scB(r.aD),y-7,col,4.5,true),dot(scB(r.bD),y+7,col,4.5))}
 a.push(txt(682,682,"Open: first site; filled: second site. Dark lines: reversal in all 3 transforms.",{size:13,color:C.muted}));
 header(a,24,575,"c","Stricter shared-roster comparisons (≥10 captures/species)");
 const scC=scale(-.30,.12,320,594);
 haxis(a,320,594,620,741,[-.3,-.2,-.1,0,.1],scC,v=>fmt(100*v,0),"Skeletal − peak-frequency excess (pp)");
 for(let [i,r] of data.fig2.strictPairs.entries()){let y=648+i*60;a.push(txt(305,y-4,forest(r.a)+" → "+forest(r.b),{anchor:"end",size:14}),txt(305,y+13,`n = ${r.n}`,{anchor:"end",size:13,color:C.muted}),line(scC(r.aD),y-7,scC(r.bD),y+7,C.dark,2),dot(scC(r.aD),y-7,C.dark,5,true),dot(scC(r.bD),y+7,C.dark,5))}
 a.push(txt(682,733,"Signs describe observed capture partition,",{size:14,color:C.muted}),txt(682,754,"not causal dominance or independent pair tests.",{size:14,color:C.muted}),txt(24,855,"Source: VNV6 / VNV6a. Equal species weights; Pinkaití conditions averaged in a, separate in b.",{size:13,color:C.muted}));
 const fig2=end(a);

 a=start(1240,850,"Conditional capture prediction","Panel a gains in 14 held forests, b separate external forest dyads, c count-vector versus mean allocation losses.");
 header(a,24,37,"a","Repeated-dyad prediction across held forests");
 a.push(txt(56,63,"14 forests · 171 dyads · 659 tables",{size:15,color:C.muted}));
 let r2=data.fig3.dyads.slice().sort((a,b)=>b.gain-a.gain),sc=scale(-.04,.045,178,591);
 haxis(a,178,591,91,584,[-.04,-.02,0,.02,.04],sc,v=>fmt(v,2),"Gain in conditional log score (nats/record)");
 for(let [i,r] of r2.entries()){let y=109+i*33;a.push(txt(166,y+5,forest(r.forest),{anchor:"end",size:14}),rect(Math.min(sc(0),sc(r.gain)),y-9,Math.abs(sc(r.gain)-sc(0)),16,r.gain>=0?C.sk:C.neg),txt(r.gain>=0?sc(r.gain)+5:sc(r.gain)-5,y+4,fmt(r.gain,3),{size:11,anchor:r.gain>=0?"start":"end",color:C.muted}))}
 a.push(txt(56,653,`Mean gain ${fmt(data.fig3.summary.z-data.fig3.summary.u,4)}; 11/14 forests improved.`,{size:15,bold:true}));
 header(a,650,37,"b","External capture table: Morro São Pedro");
 a.push(txt(682,63,"One forest; 4 overlapping supported dyads",{size:15,color:C.muted}));
 let ex=data.fig3.external,scE=scale(-.025,.05,923,1202);
 haxis(a,923,1202,91,270,[-.02,0,.02,.04],scE,v=>fmt(v,2),"Gain in conditional log score (nats/record)");
 for(let [i,r] of ex.entries()){let y=112+i*40;a.push(txt(909,y+4,pair(r.pair),{anchor:"end",size:13,italic:true}),rect(Math.min(scE(0),scE(r.gain)),y-8,Math.abs(scE(r.gain)-scE(0)),16,r.gain>=0?C.sk:C.neg))}
 a.push(txt(682,337,`Mean gain ${fmt(data.fig3.external_summary.z-data.fig3.external_summary.u,4)}; 3/4 dyads improved.`,{size:14,bold:true}),txt(682,359,"Exploratory; only one pair meets the stricter count threshold.",{size:13,color:C.muted}));
 header(a,650,405,"c","Multistratum prediction: different scoring targets");
 a.push(txt(682,432,"5 forests · 21 taxa · 1,197 captures",{size:15,color:C.muted}));
 const scM=scale(0,1.05,868,1205);haxis(a,868,1205,465,696,[0,.25,.5,.75,1],scM,v=>fmt(v,2),"Loss (nats/record; lower is better)");
 const models=data.fig3.multistratum.flatMap(r=>[{label:r.design+" · counts",z:r.joint_z,u:r.joint_u},{label:r.design+" · mean",z:r.mean_z,u:r.mean_u}]);
 for(let [i,r] of models.entries()){let y=482+i*59;a.push(txt(856,y+10,r.label,{anchor:"end",size:13}),rect(scM(0),y-6,scM(r.z)-scM(0),10,C.gray),rect(scM(0),y+8,scM(r.u)-scM(0),10,C.sk),txt(scM(r.z)+4,y+3,fmt(r.z,3),{size:10}),txt(scM(r.u)+4,y+17,fmt(r.u,3),{size:10}))}
 legend(a,840,772,[["Fixed",C.gray],["Variable",C.sk]]);
 a.push(txt(24,823,"Sources: VNV2b, EXT1, VNV3. Count-vector and mean allocation targets differ; held forests and dyads share observations.",{size:13,color:C.muted}));
 const fig3=end(a);

 a=start(1240,870,"FD of joint allocation scenarios and predictive assessment","Panel a observed FD and model allocation FD; panel b aggregate CRPS including direct reference; panel c forest-level CRPS gains for independent versus fixed and shared latent scenarios.");
 header(a,24,38,"a","Mean allocation versus mean FD");
 a.push(txt(56,63,"Five forests; fixed roster and weights",{size:15,color:C.muted}));
 legend(a,166,91,[["Skeletal",C.sk],["Peak frequency",C.ac]]);
 let fd=data.fig4.fd,scF=scale(0,.20,204,598),kfd=[["Observed","observed"],["Fixed allocation","fixed"],["FD(mean allocation)","mean_q"],["Mean scenario FD","scenario"],["Shared-slope scenarios","shared"]];
 haxis(a,204,598,111,369,[0,.05,.10,.15,.20],scF,v=>fmt(100*v,0),"Between-layer FD (%)");
 for(let [i,[label,k]] of kfd.entries()){let y=124+i*48;a.push(txt(192,y+15,label,{anchor:"end",size:14}));for(let j=0;j<2;j++){let v=fd[j][k],yy=y+j*16;a.push(rect(scF(0),yy,scF(v)-scF(0),12,j===0?C.sk:C.ac),txt(scF(v)+5,yy+10,fmt(100*v,2),{size:11}))}}
 header(a,650,38,"b","FD predictive accuracy");
 a.push(txt(682,63,"Replicate capture counts, same held forests",{size:15,color:C.muted}));
 const scP=scale(0,.16,854,1206),km=[["Direct empirical","direct"],["Flat intensity","F"],["Fixed (Z)","Z"],["Shared slope (S)","S"],["Species-specific (U)","U"]];
 haxis(a,854,1206,111,369,[0,.04,.08,.12,.16],scP,v=>fmt(v,2),"CRPS (lower is better)");
 for(let [i,[label,k]] of km.entries()){let y=124+i*48;a.push(txt(842,y+15,label,{anchor:"end",size:14}));for(let j=0;j<2;j++){let v=fd[j].crps[k],yy=y+j*16;a.push(rect(scP(0),yy,scP(v)-scP(0),12,j===0?C.sk:C.ac),txt(scP(v)+4,yy+10,fmt(v,3),{size:10}))}}
 a.push(txt(56,440,"Observed FD includes finite-count noise; model allocation FD does not.",{size:13,color:C.muted}),txt(682,440,"Direct = empirical FD distribution of other forests, not fitted regression.",{size:13,color:C.muted}));
 header(a,24,497,"c","Forest-level predictive gain from differential species responses");
 let scG=scale(-.12,.20,208,596),scH=scale(-.12,.20,842,1209),fl=fd[0].forests.map(x=>x.forest);
 for(let [idx,scX,title] of [[0,scG,"Skeletal"],[1,scH,"Peak frequency"]]){
  a.push(txt((scX(-.12)+scX(.20))/2,528,title,{anchor:"middle",bold:true,size:16}));
  haxis(a,scX(-.12),scX(.20),548,750,[-.10,-.05,0,.05,.10,.15,.20],scX,v=>fmt(v,2),"CRPS gain (baseline − U)");
  for(let [i,x] of fd[idx].forests.entries()){let y=568+i*38;const xx=scX(x.Z-x.U),yy=scX(x.S-x.U);a.push(txt(scX(-.12)-12,y+5,forest(x.forest),{anchor:"end",size:13}),line(xx,y-7,yy,y+7,C.gray,1.4),dot(xx,y-7,C.dark,5,true),dot(yy,y+7,C.dark,5))}
 }
 legend(a,324,830,[["U vs fixed Z",C.dark,true],["U vs shared S",C.dark,false]]);
 a.push(txt(24,857,"Source: VNV5 / LIT1. U and S have identical one-species marginal predictions; only their dependence scenario differs.",{size:13,color:C.muted}));
 const fig4=end(a);
 return {"Fig2_observed_partition.svg":fig2,"Fig3_capture_transfer.svg":fig3,"Fig4_joint_FD.svg":fig4}
}
const ref="0dee88b8b64ae7474e3ed35ea5555f3d87f6438c",sources=[["prospective/canopy_reference_height/VNV6_RESULT_20261206.json","41315c64a52326691bc6a93c8e407b70208c5475"],["prospective/canopy_reference_height/VNV6A_RESULT_20261206.json","b74739074ab325ac713dafd6e5b64884a42d9d8e"],["prospective/canopy_reference_height/VNV2B_RESULT_20261205.json","67169dc8c353f57451334db5e3aa9701c07644f0"],["prospective/canopy_reference_height/VNV3_RESULT_20261205.json","42a05a71a0642a9ffb576c0639521f82a89ed505"],["prospective/canopy_reference_height/VNV5_RESULT_20261206.json","75a1abb7d060699755b77470edda9d1d6100c955"],["prospective/canopy_reference_height/integrated_synthesis_20261206/LIT1_DIRECT_FD_RESULT.json","214e3f867b7cc8424980e990862c0f81e0ad1b50"],["prospective/canopy_reference_height/independent_panel_20261206/EXT1_RESULT.json","6be2ddadeae74aa9546f9629f43f12eada80ed8c"],["prospective/canopy_reference_height/VNV4_RESULT_20261206.json","ce5b664c9b4efefabfca19ba197bd9a80bc1f04b"]],dir="prospective/canopy_reference_height/integrated_synthesis_20261206/figures/";const d=extract(sources.map(([p,sha])=>{const b=execFileSync('git',['show',ref+':'+p],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==sha)throw Error('pin '+p);return b.toString('utf8')}));d.sources=sources.map(([path,blob])=>({ref,path,blob}));mkdirSync(dir,{recursive:true});writeFileSync(dir+'FIGURE_DATA.json',JSON.stringify(d,null,2)+'\n');for(let [k,v] of Object.entries(figures(d)))writeFileSync(dir+k,v);
