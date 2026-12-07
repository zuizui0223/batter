export function analyse(amanaText,oldAmanaText,bdffpText,belarusText) {
function csv(s){let a=s.trim().split(/\r?\n/).map(l=>l.split(","));let h=a.shift();return a.map(l=>Object.fromEntries(h.map((k,i)=>[k,l[i]])))}
const sum=a=>a.reduce((s,v)=>s+v,0),mean=a=>sum(a)/a.length,uniq=a=>[...new Set(a)],norm=s=>s.toLowerCase().trim().replaceAll(" ","_").replace("lasiurus_blossevilli","lasiurus_blossevillii").replace("lasiurus_blossevilliii","lasiurus_blossevillii");
const amana=csv(amanaText),old=csv(oldAmanaText),bd=csv(bdffpText),be=csv(belarusText);
if(amana.length!==22||old.length!==22||bd.length!==10||be.length!==42)throw Error("source size");
let oldmap=Object.fromEntries(old.map(x=>[norm(x.species),x]));
for(let x of amana){let y=oldmap[x.species];if(!y||+x.forest_low!==+y.ground||+x.forest_mid!==+y.subcanopy||+x.forest_high!==+y.canopy)throw Error("forest readback mismatch "+x.species)}
const codes={Pnat:"pipistrellus_nathusii",Ppyg:"pipistrellus_pygmaeus",Vmur:"vespertilio_murinus",Mnat:"myotis_nattereri",Mdas:"myotis_dasycneme",Bbar:"barbastella_barbastellus",Mdau:"myotis_daubentonii",Ppip:"pipistrellus_pipistrellus",Enil:"eptesicus_nilssonii",Nlei:"nyctalus_leisleri",Nnoc:"nyctalus_noctula",Eser:"eptesicus_serotinus",Malc:"myotis_alcathoe"};
let src=[];
const offsetAmana=Math.log((4936/4649)/(4143/4175));
for(let x of amana.filter(x=>x.status==="admitted"))src.push({source:"Amana_riparian",species:x.species,guild:x.guild,a:+x.riparian_high,b:+x.forest_high,c:+x.riparian_low,d:+x.forest_low,mid_open:+x.riparian_mid,mid_closed:+x.forest_mid,offset:offsetAmana});
for(let x of bd)for(let context of ["edge","secondary"])src.push({source:"BDFFP_"+context,species:norm(x.taxon),guild:"",a:+x[context+"_high"],b:+x.primary_high,c:+x[context+"_low"],d:+x.primary_low,offset:0});
for(let [code,species] of Object.entries(codes)){const n=(structure,height)=>sum(be.filter(x=>x.structure===structure&&x.height===height).map(x=>+x[code]));src.push({source:"Belarus_E1",species,guild:"",a:n("gap","high"),b:n("closed canopy","high"),c:n("gap","low"),d:n("closed canopy","low"),mid_open:n("gap","mid"),mid_closed:n("closed canopy","mid"),offset:0})}
function conditional(a,b,c,d,theta){const H=a+b,L=c+d,O=a+c,lo=Math.max(0,O-L),hi=Math.min(H,O);if(hi<=lo)throw Error("degenerate");
let w=0,max=0,obs=lo===a?0:NaN,ls=0;for(let k=lo;k<hi;k++){w+=Math.log(H-k)-Math.log(k+1)+Math.log(O-k)-Math.log(L-O+k+1)+theta;if(w>max){ls=ls*Math.exp(max-w)+1;max=w}else ls+=Math.exp(w-max);if(k+1===a)obs=w}
if(!Number.isFinite(obs))throw Error("obs support");return obs-(max+Math.log(ls+Math.exp(-max)))}
const beta=1.9048427632886614,rows=[],summaries=[];
for(let [scenario,minContext,minHeight,effortScale] of [["primary",5,1,1],["min1",1,1,1],["min10",10,1,1],["min5height5",5,5,1],["effort_half",5,1,.5],["effort_double",5,1,2]]){
for(let x of src){if(!x.source.startsWith("BDFFP")&&effortScale!==1)continue;let {a,b,c,d}=x,n=a+b+c+d;if(a+c<minContext||b+d<minContext||a+b<minHeight||c+d<minHeight||Math.min(a+b,a+c)<=Math.max(0,a+c-c-d))continue;
const offset=x.offset+Math.log(effortScale),effect=Math.log((a+.5)*(d+.5)/((b+.5)*(c+.5)))-offset,raw=Math.sign(a*d-Math.exp(offset)*b*c);
const base=conditional(a,b,c,d,offset),pos=conditional(a,b,c,d,offset+beta),neg=conditional(a,b,c,d,offset-beta);
rows.push({...x,scenario,n,offset,effect,raw,base_loss:-base/n,positive_loss:-pos/n,negative_loss:-neg/n,positive_gain:(pos-base)/n,negative_gain:(neg-base)/n});}}
function median(a){let b=[...a].sort((x,y)=>x-y);return (b[Math.floor((b.length-1)/2)]+b[Math.floor(b.length/2)])/2}
for(let source of uniq(rows.map(x=>x.source)))for(let scenario of uniq(rows.filter(x=>x.source===source).map(x=>x.scenario))){
let a=rows.filter(x=>x.source===source&&x.scenario===scenario),genera=uniq(a.map(x=>x.species.split("_")[0]));const genusMean=key=>mean(genera.map(g=>mean(a.filter(x=>x.species.startsWith(g+"_")).map(x=>x[key]))));
summaries.push({source,scenario,species:a.length,genera:genera.length,records:sum(a.map(x=>x.n)),raw_positive:a.filter(x=>x.raw>0).length,raw_negative:a.filter(x=>x.raw<0).length,raw_zero:a.filter(x=>!x.raw).length,mean_log_OR:mean(a.map(x=>x.effect)),median_log_OR:median(a.map(x=>x.effect)),genus_mean_log_OR:genusMean("effect"),min_log_OR:Math.min(...a.map(x=>x.effect)),max_log_OR:Math.max(...a.map(x=>x.effect)),positive_gain:mean(a.map(x=>x.positive_gain)),negative_gain:mean(a.map(x=>x.negative_gain)),genus_positive_gain:genusMean("positive_gain"),positive_wins:a.filter(x=>x.positive_gain>0).length,negative_wins:a.filter(x=>x.negative_gain>0).length});}
const audit={source_rows:src.length,amana_forest_matches:amana.length,effort_offset_amana:offsetAmana,development_beta_high_low:beta};
// Cross-product check: central hypergeometric mass for a=b=c=d=1 is 2/3.
if(Math.abs(Math.exp(conditional(1,1,1,1,0))-2/3)>1e-12)throw Error("conditional check");
return {audit,summaries,rows};
}
import {readFileSync,writeFileSync} from "node:fs";
import {fileURLToPath} from "node:url";
import {dirname,join} from "node:path";
const here=dirname(fileURLToPath(import.meta.url));
const base=join(here,"../macro_community_fd/wing_call_transfer");
const inputs=[join(here,"amana_table1.csv"),join(base,"multicontinent_strata_profiles/amana_forest.csv"),join(base,"structure_height_transfer/bdffp.csv"),join(base,"multicontinent_strata_profiles/belarus_matched_nights.csv")];
if(process.argv[1]===fileURLToPath(import.meta.url)){const out=analyse(...inputs.map(x=>readFileSync(x,"utf8")));writeFileSync(join(here,"result.json"),JSON.stringify(out,null,2)+"\n");console.log(JSON.stringify(out.summaries,null,2));}
