// Reproduce support figures using pinned blobs.
const {execFileSync}=require('child_process'),crypto=require('crypto'),{writeFileSync}=require('fs');
function render(src){
const [V,A,D]=src.map(JSON.parse),ink="#202A33",muted="#52616E",grid="#DCE3E8",teal="#137F77",orange="#B66B20",gray="#A1ADB5",blue="#294963";
const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;");
const t=(x,y,s,size=16,anchor="start",col=ink,bold=false)=>`<text x="${x}" y="${y}" font-size="${size}" text-anchor="${anchor}" fill="${col}" font-weight="${bold?700:400}">${esc(s)}</text>`;
const r=(x,y,w,h,c,stroke="none",rx=0)=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="${rx}" fill="${c}" stroke="${stroke}"/>`;
const l=(x,y,X,Y,c=grid,w=1,dash="")=>`<line x1="${x}" y1="${y}" x2="${X}" y2="${Y}" stroke="${c}" stroke-width="${w}"${dash?` stroke-dasharray="${dash}"`:""}/>`;
const d=(x,y,c)=>`<circle cx="${x}" cy="${y}" r="7" fill="${c}"/>`;
function start(W,H,title,description){return [`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img"><title>${esc(title)}</title><desc>${esc(description)}</desc>${r(0,0,W,H,"white")}<g font-family="Arial, Helvetica, sans-serif">`]}
const end=a=>a.join("\n")+"\n</g></svg>\n";
function h(a,x,y,k,title){a.push(t(x,y,k,23,"start",ink,true),t(x+32,y,title,18,"start",ink,true))}
function arrow(a,x,y,X,Y){a.push(l(x,y,X,Y,muted,1.6),`<path d="M${X-6} ${Y-9} L${X} ${Y} L${X+6} ${Y-9}" fill="none" stroke="${muted}" stroke-width="1.6"/>`)}
let a=start(1240,745,"Species allocations and joint functional partition","Conceptual illustration of fixed species rosters and three predictive dependence scenarios with identical marginals; separate empirical analysis panels.");
h(a,24,38,"a","Ecological question and observation target");
a.push(r(37,64,1165,104,"#F3F6F7",grid,9),t(620,92,"Regional species pool and measured species traits",21,"middle",ink,true),t(620,121,"Horizontal range models constrain candidate taxa; they do not identify local height allocation.",16,"middle"),t(620,146,"Observed roster and species totals are held fixed in the conditional prediction tests.",16,"middle",muted));
arrow(a,620,168,620,198);
a.push(r(37,198,1165,89,"#F3F8F7",grid,9),t(620,225,"Species-specific allocations among sampled forest strata",20,"middle",ink,true),t(620,252,"Capture observation: height intervals, nominal effort and unknown detectability",16,"middle"),t(620,274,"Trait variance among layers is the response; height is not a fixed trait.",14,"middle",muted));
arrow(a,620,287,620,316);
h(a,24,343,"b","Same one-species marginal allocation; different joint FD (theoretical example)");
const cases=[{label:"Shared",p:[[0,0],[1,1]],fd:"0%"},{label:"Independent",p:[[0,0],[0,1],[1,0],[1,1]],fd:"50%"},{label:"Opposite",p:[[0,1],[1,0]],fd:"100%"}];
for(let [i,c] of cases.entries()){let x=36+i*400;a.push(r(x,365,369,204,"#FAFBFC",grid,8),t(x+184,394,c.label,19,"middle",ink,true));let tileW=68,gap=10,total=c.p.length*tileW+(c.p.length-1)*gap,startX=x+(369-total)/2;for(let [j,p] of c.p.entries()){let X=startX+j*(tileW+gap);a.push(r(X,412,tileW,84,"white",gray,5),l(X,454,X+tileW,454,gray,1,"4 3"),d(X+21,p[0]===0?434:475,teal),d(X+48,p[1]===0?434:475,orange))}a.push(t(x+184,528,c.fd,28,"middle",ink,true),t(x+184,551,"Expected between-layer fraction",14,"middle",muted))}
a.push(t(620,597,"Each species is in either layer with probability 0.5 in every scenario. FD of the mean allocation is zero in all three.",15,"middle",muted));
h(a,24,642,"c","Empirical evidence evaluated at three different supports");
for(let [i,x] of [{lab:"Matched trait partition",sub:"8 forests / 28 taxa / 4,352 captures"},{lab:"Repeated dyad prediction",sub:"14 forests / 171 dyads / 659 tables"},{lab:"Multistratum FD prediction",sub:"5 forests / 21 taxa / 1,197 captures"}].entries()){let X=40+i*400;a.push(t(X,672,x.lab,17,"start",ink,true),t(X,696,x.sub,15,"start",muted))}
a.push(t(40,730,"Distinct overlapping analysis supports, not additive samples. Panel b is a mathematical illustration, not observed bat behavior.",13,"start",muted));
const fig1=end(a);
let seen=new Map();for(let x of V.results.primary.predictions){if(seen.has(x.f)&&JSON.stringify(seen.get(x.f))!==JSON.stringify(x.bands))throw Error("geometry mismatch");seen.set(x.f,x.bands)}
if(seen.size!==5)throw Error("forest count");
const sum=x=>x.reduce((s,v)=>s+v,0);for(let m of ["fixed","mixture"])if(Math.abs(sum(A.summary[m].q)-1)>1e-12)throw Error("profile closure");
a=start(1240,790,"Observation support and whole-height nonidentification","Nominal sampled intervals, modeled seven-band allocations, and exact observationally equivalent FD scenarios.");
h(a,24,36,"a","Nominal height support in the multistratum panel");
const labels={Amana:"Amanã",Madre_Selva:"Madre Selva",Mocoa:"Mocoa",Paranapiacaba:"Paranapiacaba",SaltoMorato:"Salto Morato"};
const X=v=>180+v/35*422;
for(let j=0;j<=7;j++){let x=X(j*5);a.push(l(x,85,x,305,grid),t(x,327,String(j*5),14,"middle",muted))}
for(let [i,[f,bands]] of [...seen].entries()){let y=100+i*43;a.push(t(168,y+13,labels[f]||f,14,"end"),r(X(0),y,X(35)-X(0),24,"#F1F4F6",grid,2));for(let [lo,hi] of bands)a.push(r(X(lo),y,X(hi)-X(lo),24,blue,"none",2))}
a.push(t(391,355,"Height above ground (m)",15,"middle"),t(56,388,"Shaded bands = nominal sampled intervals, not complete volume coverage.",13,"start",muted),t(56,408,"Salto upper limit 25 m is a modeling assumption (15/35 m sensitivities).",13,"start",muted));
h(a,650,36,"b","Seven-band scenario on the same five forests");
const Y=v=>320-v/.4*224;
for(let j=0;j<=4;j++){let y=Y(j*.1);a.push(l(724,y,1205,y,grid),t(713,y+5,String(j*10),14,"end",muted))}
for(let [i,v] of A.summary.fixed.q.entries()){let x=737+i*66;a.push(r(x,Y(v),23,320-Y(v),gray),r(x+26,Y(A.summary.mixture.q[i]),23,320-Y(A.summary.mixture.q[i]),teal),t(x+24,342,`${i*5}–${i*5+5}`,13,"middle",muted))}
a.push(t(964,369,"Height band (m)",15,"middle"),t(683,77,"Modeled mass (%)",14),r(759,392,13,13,gray),t(778,403,"Fixed",14),r(861,392,13,13,teal),t(880,403,"Variable",14),t(683,433,`Outside sampled union: ${(100*A.summary.fixed.out).toFixed(1)}% fixed, ${(100*A.summary.mixture.out).toFixed(1)}% variable.`,14,"start",muted));
h(a,24,476,"c","Identical sampled-layer probabilities do not identify whole-height FD");
const examples=D.supplement.whole_height_counterexamples;
const sc=v=>385+v/.4*749;for(let j=0;j<=4;j++){let x=sc(j*.1);a.push(l(x,526,x,697,grid),t(x,720,String(j*10),14,"middle",muted))}
for(let [i,x] of examples.entries()){let y=552+i*82;a.push(t(361,y+15,i===0?"Skeletal (D3 sorting)":"Peak frequency (PF sorting)",16,"end"),r(sc(0),y-8,sc(x.shared)-sc(0),17,gray),r(sc(0),y+13,sc(x.sorted)-sc(0),17,teal),t(sc(x.shared)+7,y+5,(100*x.shared).toFixed(2)+"%",13),t(sc(x.sorted)+7,y+26,(100*x.sorted).toFixed(2)+"%",13))}
a.push(t(760,750,"Between-height FD fraction (%)",15,"middle"),r(383,498,13,13,gray),t(402,509,"Common unobserved band",14),r(652,498,13,13,teal),t(671,509,"Trait-sorted unobserved bands",14),t(24,780,"Sources: VNV3 / VNV3a / VNV4. Panel c assigns 50% outside sampled support; feasible examples, not observed use or sharp bounds.",13,"start",muted));
const fig5=end(a);
return {"Fig1_concept_and_support.svg":fig1,"Fig5_height_support.svg":fig5};
}
const sources=[{"ref":"0dee88b8b64ae7474e3ed35ea5555f3d87f6438c","path":"prospective/canopy_reference_height/VNV3_RESULT_20261205.json","blob":"42a05a71a0642a9ffb576c0639521f82a89ed505"},{"ref":"0dee88b8b64ae7474e3ed35ea5555f3d87f6438c","path":"prospective/canopy_reference_height/VNV3A_RESULT_20261205.json","blob":"4b6096be87191aae0f64d2a441d13675ddb68b2e"},{"ref":"a2dcd5136ceb5c2e7f3ece9ce9f2cc08a5389476","path":"prospective/canopy_reference_height/integrated_synthesis_20261206/figures/FIGURE_DATA.json","blob":"29be59c948b9e253437479e2f8fda08c3247cf50"}],dir="prospective/canopy_reference_height/integrated_synthesis_20261206/figures/";const svg=render(sources.map(({ref,path,blob})=>{const b=execFileSync('git',['show',ref+':'+path],{maxBuffer:4194304});if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==blob)throw Error('pin');return b.toString('utf8')}));for(let [k,v] of Object.entries(svg))writeFileSync(dir+k,v);
