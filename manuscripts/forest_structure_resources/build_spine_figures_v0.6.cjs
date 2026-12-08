function figures(d){
 const cs=["#365B8C","#2C817C","#B9BFC5"],esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;");
 const txt=(x,y,s,size=13,more="")=>`<text x="${x}" y="${y}" font-family="Arial, sans-serif" font-size="${size}" fill="#202932" ${more}>${esc(s)}</text>`;
 const start=(w,h)=>`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}"><rect width="${w}" height="${h}" fill="white"/>`;
 let s=start(840,430)+txt(18,27,"A common allocation hierarchy across trait-support conditions",19,'font-weight="bold"')+txt(18,49,"Estimated latent and balanced-reference variance shares (%)",13);
 const x0=246,w=565, y0=86,h=26,dy=42;
 for(let i=0;i<d.spine.length;i++){let a=d.spine[i],x=x0,y=y0+i*dy;s+=txt(18,y+17,a.name,13);a.p.forEach((p,k)=>{s+=`<rect x="${x}" y="${y}" width="${p*w}" height="${h}" fill="${cs[k]}"/>`;if(p>.1)s+=`<text x="${x+p*w/2}" y="${y+17}" font-family="Arial,sans-serif" font-size="13" text-anchor="middle" fill="white">${(p*100).toFixed(1)}</text>`;x+=p*w});}
 for(let k=0;k<=4;k++){let x=x0+w*k/4;s+=`<line x1="${x}" y1="367" x2="${x}" y2="372" stroke="#333"/>`+txt(x,386,String(k*25),12,'text-anchor="middle"')}
 const legends=["Baseline","Structured forest context","Other species × forest"];let x=18;for(let i=0;i<3;i++){s+=`<rect x="${x}" y="402" width="12" height="12" fill="${cs[i]}"/>`+txt(x+17,412,legends[i],12);x+=[140,230,0][i]}s+="</svg>";
 let q=start(920,460)+txt(18,26,"Cross-genus transfer and trait-block contributions",19,'font-weight="bold"');
 const names=["C","P","T","E"],xs=[100,188,276,364],yp=v=>300-(v-.55)/.22*220;
 q+=txt(18,55,"A  Held-out recorded-allocation loss",15,'font-weight="bold"');
 for(let a=.55;a<=.771;a+=.05){let y=yp(a);q+=`<line x1="70" y1="${y}" x2="420" y2="${y}" stroke="#d9dfe4"/>`+txt(61,y+4,a.toFixed(2),11,'text-anchor="end"')}
 for(let [j,arr] of [d.transfer.forest,d.transfer.strict].entries()){let c=cs[j];q+=`<polyline points="${arr.map((a,i)=>`${xs[i]},${yp(a)}`).join(" ")}" fill="none" stroke="${c}" stroke-width="2.5"/>`;arr.forEach((a,i)=>{q+=`<circle cx="${xs[i]}" cy="${yp(a)}" r="5" fill="${c}"/>`+txt(xs[i]+(j?6:-6),yp(a)+(j?-7:16),a.toFixed(3),10,`text-anchor="${j?"start":"end"}"`)})}
 xs.forEach((x,i)=>q+=txt(x,320,names[i],13,'text-anchor="middle"'));q+=txt(70,347,"● Forest holdout (94 rows)",12,`style="fill:${cs[0]}"`)+txt(70,367,"● Forest + genus (88 rows)",12,`style="fill:${cs[1]}"`);
 q+=txt(455,55,"B  Strict trait-block diagnostic (86 rows)",15,'font-weight="bold"');
 const xx=[515,595,675,755,835],y2=v=>300-(v-.55)/.15*220;
 for(let a=.55;a<=.701;a+=.05){let y=y2(a);q+=`<line x1="484" y1="${y}" x2="898" y2="${y}" stroke="#d9dfe4"/>`+txt(477,y+4,a.toFixed(2),11,'text-anchor="end"')}
 d.trait.loss.forEach((a,i)=>q+=`<circle cx="${xx[i]}" cy="${y2(a)}" r="6" fill="${i===4?cs[1]:cs[0]}" stroke="white" stroke-width="1"/>`+txt(xx[i],y2(a)-8,a.toFixed(3),12,'text-anchor="middle"')+txt(xx[i],320,d.trait.models[i],13,'text-anchor="middle"'));
 q+=txt(455,350,"Net P→T CE gain attribution",13,'font-weight="bold"');let xx0=455;let total=d.trait.shapley.reduce((a,b)=>a+b,0);const colors=[cs[0],cs[1],"#C78A48"];d.trait.shapley.forEach((a,i)=>{let f=a/total;q+=`<rect x="${xx0}" y="363" width="${f*440}" height="22" fill="${colors[i]}"/>`;if(f>.1)q+=`<text x="${xx0+f*220}" y="378" fill="white" font-family="Arial" font-size="12" text-anchor="middle">${(f*100).toFixed(1)}%</text>`;xx0+=f*440});
 q+=txt(455,405,"Forearm + AR 45.5%   |   Digits 47.0%   |   PF 7.5%",12)+txt(18,440,"Lower cross entropy is better. Different support in A and B; no cross-panel absolute-loss comparison.",12);q+="</svg>";
 return [s,q]
}
if(require.main===module){const fs=require('fs'),path=require('path'),p=__dirname,d=JSON.parse(fs.readFileSync(path.join(p,'FIGURE_INPUTS_v0.6.json'),'utf8'));figures(d).forEach((x,i)=>fs.writeFileSync(path.join(p,'figures',`fig${i+1}_spine_v0.6.svg`),x));}
module.exports=figures;
