function figures(d){
 const navy="#365B8C",teal="#24847A",orange="#C27C45",ink="#202932",gray="#687681",grid="#DCE2E8";let s="";
 const esc=x=>String(x).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;");
 const text=(x,y,v,size=13,more="")=>`<text x="${x}" y="${y}" font-family="Arial, sans-serif" font-size="${size}" fill="${ink}" ${more}>${esc(v)}</text>`;
 const line=(x,y,x2,y2,stroke=grid,w=1,more="")=>`<line x1="${x}" y1="${y}" x2="${x2}" y2="${y2}" stroke="${stroke}" stroke-width="${w}" ${more}/>`;
 const dot=(x,y,c,r=5)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${c}" stroke="white" stroke-width="1"/>`;
 const rect=(x,y,w,h,c)=>`<rect x="${x}" y="${y}" width="${Math.max(0,w)}" height="${h}" fill="${c}"/>`;
 const start=(w,h,title)=>`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}"><rect width="${w}" height="${h}" fill="white"/>`+text(20,29,title,20,'font-weight="bold"');
 const title=(x,y,v)=>text(x,y,v,15,'font-weight="bold"');
 const note=(x,y,v)=>text(x,y,v,11,`style="fill:${gray}"`);
 const center=(x,y,v,size=11)=>text(x,y,v,size,'text-anchor="middle"');
 const scale=(lo,hi,x0,x1)=>v=>x0+(v-lo)/(hi-lo)*(x1-x0);
 const axis=(f,vals,y,fmt)=>vals.map(v=>line(f(v),y,f(v),y+5,gray)+center(f(v),y+19,fmt(v))).join("");
 const badge=(x,y,c,v)=>dot(x,y-4,c,4)+text(x+10,y,v,12);
 // Fig 3
 s=start(940,660,"Forest context: observed heterogeneity and limited transfer");
 s+=title(20,60,"A  Phylogenetically structured forest context")+note(20,80,"Latent variance share; conditional score-reference tail ranks");
 let aX=scale(0,60,135,410);d.context.share.forEach((r,i)=>{let y=100+i*38;s+=text(20,y+15,r[0],13)+rect(aX(0),y,aX(r[1])-aX(0),22,i?orange:navy)+text(aX(r[1])+7,y+15,`${r[1].toFixed(1)}%  (p=${r[2]})`,12);});s+=axis(aX,[0,20,40,60],176,v=>v+"%")+note(20,213,"No calibrated interval for the shares or test of method difference.");
 s+=title(485,60,"B  Recorded community differences")+note(485,80,"Mean absolute species-TV difference; 35 forest pairs");
 let bX=scale(0,.22,567,910);const obs=d.context.community.observed;s+=line(bX(obs),94,bX(obs),219,ink,1.5,'stroke-dasharray="4 3"')+text(bX(obs)-5,92,`Observed ${obs.toFixed(3)}`,11,'text-anchor="end"');
 d.context.community.reference.forEach((r,i)=>{let y=112+i*40;s+=text(485,y+4,`rho ${r[0]}`,12)+line(bX(r[1]),y,bX(r[2]),y,gray,2)+dot(bX(r[1]),y,navy,5)+line(bX(r[2]),y-6,bX(r[2]),y+6,gray,1.5);});s+=axis(bX,[0,.05,.10,.15,.20],219,v=>v.toFixed(2))+note(485,257,"Point = reference mean; cap = upper 95% reference quantile.");
 s+=title(20,289,"C  Adding forest/context terms to the baseline-trait model")+note(20,307,"CE(T) − CE(E), positive means lower held-out loss");
 let fx=scale(-.19,.12,210,900);s+=line(fx(0),328,fx(0),586,gray,1.5);
 const n=d.context.forest.length;for(let i=0;i<n;i++){let r=d.context.forest[i],q=d.context.strict.find(x=>x[0]===r[0]),y=338+23*i;s+=text(20,y+4,r[0].replaceAll("_"," "),12)+line(fx(r[1]),y,fx(q[1]),y,"#CBD4DD")+dot(fx(r[1]),y-3,navy)+dot(fx(q[1]),y+3,teal);}
 let y=580;s+=text(20,y+4,"Mean",12,'font-weight="bold"')+dot(fx(d.context.mean[0]),y-3,navy,6)+dot(fx(d.context.mean[1]),y+3,teal,6)+axis(fx,[-.15,-.10,-.05,0,.05,.10],600,v=>v.toFixed(2))+badge(20,638,navy,"Forest (94 rows)")+badge(220,638,teal,"Forest + genus (88 rows)")+note(505,638,"5/10 forest gains in each split. No environmental promotion.")+"</svg>";
 // Fig 4
 let q=start(940,540,"Regional geography: lineage composition, foliage and food");
 q+=title(20,61,"A  Clade reconstruction at common support")+note(20,81,"234 taxa, 7,264 cells; 20-Ma cut; known mapped clade composition");
 let cx=scale(0,100,105,422);d.macro.clade.forEach((r,i)=>{let y=101+i*39;q+=text(20,y+15,r[0],13)+rect(cx(0),y,cx(r[1])-cx(0),23,navy)+text(cx(r[1])-7,y+15,r[1].toFixed(1)+"%",12,'text-anchor="end" style="fill:white"');});q+=axis(cx,[0,25,50,75,100],220,v=>v+"%")+note(20,257,"Reduction in reconstruction loss, not out-of-region prediction.");
 q+=title(480,61,"B  Foliage-height diversity associations")+note(480,81,"Standardized partial slope; different response/region support");
 let bx=scale(-.45,.75,506,906);q+=line(bx(0),97,bx(0),213,gray,1.5,'stroke-dasharray="3 3"');
 d.macro.foliage.forEach((r,i)=>{let y=132+62*i;q+=text(480,y-20,r[0],13)+line(bx(r[2]),y,bx(r[3]),y,navy,2)+line(bx(r[2]),y-5,bx(r[2]),y+5,navy)+line(bx(r[3]),y-5,bx(r[3]),y+5,navy)+dot(bx(r[1]),y,i?teal:navy,6)+note(480,y+17,r[4]);});q+=axis(bx,[-.4,-.2,0,.2,.4,.6],222,v=>v.toFixed(1))+note(480,257,"Bootstrap intervals; composition test is post-outcome.");
 q+=title(20,300,"C  Documented food geography adds horizontal predictive information")+note(20,321,"Held botanical-area groups; percent MSE reduction from adding food geography");
 let dx=scale(0,32,145,890);d.macro.food.forEach((r,i)=>{let y=342+i*58;q+=text(20,y+17,r[0],13)+rect(dx(0),y,dx(r[1])-dx(0),18,navy)+rect(dx(0),y+21,dx(r[2])-dx(0),18,teal)+text(dx(r[1])+7,y+14,r[1].toFixed(1)+"%",12)+text(dx(r[2])+7,y+35,r[2].toFixed(1)+"%",12);});q+=axis(dx,[0,10,20,30],464,v=>v+"%")+badge(20,506,navy,"Original environment")+badge(270,506,teal,"Environment + 16-bin profile PCs")+note(20,527,"Separate lineages and mapped ranges; not measured local food supply or a causal effect.")+"</svg>";
 // Fig 5
 let z=start(940,625,"Layered projections reveal information, not calibrated flight height");
 z+=title(20,60,"A  Earlier two-layer scenario: pair overlap")+note(20,81,"Schoener D, same horizontal support; 1 = complete overlap");
 let ax=scale(.5,1,325,902);d.projection.overlap.forEach((r,i)=>{let y=112+i*43;z+=text(20,y+4,r[0],13)+line(ax(r[1]),y,ax(r[2]),y,gray,2)+dot(ax(r[1]),y,navy,6)+dot(ax(r[2]),y,teal,6)+text(ax(r[1])-4,y-10,r[1].toFixed(3),11,'text-anchor="end"')+text(ax(r[2])+3,y+18,r[2].toFixed(3),11,'text-anchor="start"');});z+=axis(ax,[.5,.6,.7,.8,.9,1],184,v=>v.toFixed(1))+badge(20,222,navy,"Horizontal")+badge(150,222,teal,"Layered")+note(325,222,"71 mapped taxa, 619 cells; not observed overlap.");
 z+=title(20,265,"B  Seven-band prototype: recorded allocation loss")+note(20,286,"Known nominal effort; lower CE is better; different holdout support");
 let ex=scale(.72,.91,205,445);d.projection.bands.forEach((r,i)=>{let y=320+i*58;z+=text(20,y+4,r[0],12)+line(ex(r[1]),y,ex(r[2]),y,gray,2)+dot(ex(r[1]),y,navy,5)+dot(ex(r[2]),y,teal,5)+center(ex(r[1]),y-12,r[1].toFixed(3))+center(ex(r[2]),y+19,r[2].toFixed(3));});z+=axis(ex,[.74,.78,.82,.86,.90],478,v=>v.toFixed(2))+badge(20,519,navy,"Flat")+badge(135,519,teal,"Full profile");
 z+=title(480,265,"C  Community forecast against stronger references")+note(480,286,"Species TV MAE; known totals for count-conditioned references");
 let hx=scale(.1,.25,660,910);d.projection.fd.forEach((r,i)=>{let y=320+i*58;z+=text(480,y+4,r[0],12)+line(hx(r[1]),y,hx(r[2]),y,gray,2)+dot(hx(r[1]),y,navy,5)+dot(hx(r[2]),y,teal,5)+center(hx(r[1]),y-12,r[1].toFixed(3))+center(hx(r[2]),y+19,r[2].toFixed(3));});z+=axis(hx,[.10,.15,.20,.25],478,v=>v.toFixed(2))+badge(480,519,navy,"Reference")+badge(645,519,teal,"Canopy model");
 z+=note(20,558,"B: 22 training taxa / 6 landscapes; Salto exclusion reverses full-model advantage.")+note(20,579,"C: ordinary reference = training mean; joint reference = common allocation under indicated count model.")+note(20,600,"Separate conditional endpoints. No continuous-height, occupancy or local functional-diversity calibration.")+"</svg>";
 return [s,q,z]
}
if(require.main===module){const fs=require('fs'),p=require('path'),d=JSON.parse(fs.readFileSync(p.join(__dirname,'FIGURE_INPUTS_CONTEXT_MACRO_v0.6.json'),'utf8'));const names=['fig3_context_v0.6.svg','fig4_macro_v0.6.svg','fig5_projection_v0.6.svg'];figures(d).forEach((s,i)=>fs.writeFileSync(p.join(__dirname,'figures',names[i]),s));}
module.exports=figures;
