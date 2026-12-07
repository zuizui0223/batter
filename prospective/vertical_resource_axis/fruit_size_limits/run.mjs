// node run.mjs <seven pinned CSVs in order> > full.json
import fs from 'node:fs';import crypto from 'node:crypto';const sources=[
  {
    "ref": "analysis/old-world-resource-geography-20261206",
    "path": "prospective/macro_layered_sdm/results/b65a/link_source_reconciliation.csv",
    "sha": "004556a300a1a0dcafc6317d46fc4e828a11c0ae"
  },
  {
    "ref": "analysis/old-world-resource-geography-20261206",
    "path": "prospective/macro_layered_sdm/results/b65a/link_publication_admission.csv",
    "sha": "cc66e204880b917425c9cae5c4fb09abb54a37ef"
  },
  {
    "ref": "analysis/old-world-resource-geography-20261206",
    "path": "prospective/macro_layered_sdm/results/b65a/original_bat_network_geography.csv",
    "sha": "a253fa838f4919f066e172a98d12da8343494625"
  },
  {
    "ref": "analysis/old-world-resource-geography-20261206",
    "path": "prospective/macro_layered_sdm/results/b65a/study_admission_status.csv",
    "sha": "7473b673c0a6f03c326dfa07b980f24ad5c985ee"
  },
  {
    "ref": "analysis/vertical-diet-context-20261206",
    "path": "prospective/macro_layered_sdm/B64A_TRAIT_SOURCE_AUDIT.csv",
    "sha": "5b624fe4fe857d0fa7c92d834267f927dc2ab1c3"
  },
  {
    "ref": "analysis/vertical-diet-context-20261206",
    "path": "prospective/macro_layered_sdm/B64A_SOURCE_EVIDENCE_WITH_TRAITS.csv",
    "sha": "fd87b8d5a037413bc0a0c8cfd24bbe3544cd067a"
  },
  {
    "ref": "analysis/vertical-niche-ecological-synthesis-20261206",
    "path": "prospective/acoustic_coexistence/range_vertical_species.csv",
    "sha": "dfd542ccdd9ca4a98ba5dd452971b767ecafc727"
  }
];
const b=process.argv.slice(2).map(p=>fs.readFileSync(p));if(b.length!==7)throw Error('seven inputs');for(let i=0;i<7;i++)if(crypto.createHash('sha1').update(Buffer.from('blob '+b[i].length+'\0')).update(b[i]).digest('hex')!==sources[i].sha)throw Error('input SHA '+i);
function analyse(...input){
const eps=1e-10,req=(x,m)=>{if(!x)throw Error(m)},sum=a=>a.reduce((x,y)=>x+y,0),mean=a=>sum(a)/a.length,uniq=a=>[...new Set(a)],key=(...a)=>a.join("|"),norm=s=>s.normalize("NFKC").toLowerCase().replaceAll("_"," ").replace(/\s+/g," ").trim(),gen=s=>s.split(" ")[0];
function csv(s){let out=[],row=[],v="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){v+='"';i++}else if(c==='"')q=false;else v+=c}else if(c==='"')q=true;else if(c===","){row.push(v);v=""}else if(c==="\n"){row.push(v.replace(/\r$/,""));out.push(row);row=[];v=""}else v+=c}if(row.length||v.length){row.push(v);out.push(row)}const h=out.shift();return out.filter(r=>r.length>1).map(r=>{req(r.length===h.length,"csv");return Object.fromEntries(h.map((k,i)=>[k,r[i]]))})}
const gb=(a,f)=>{const m=new Map;for(const r of a){const k=f(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m};
const [R,A,G,S,T,O,M]=input.map(csv);req(R.length===1917&&A.length===1917&&G.length===110&&S.length===62&&O.length===386,"source counts");
const am=new Map(A.map(r=>[r.source_excel_row,r])),gm=new Map(G.map(r=>[key(r["study.id"],r["net.id"]),r])),sm=new Map(S.map(r=>[r.study_id,r]));req(am.size===A.length&&gm.size===G.length&&sm.size===S.length,"join uniqueness");
const tr=T.filter(r=>r.axis==="FRDIAM"&&+r.value_excluding_documented_photographs>0),tw=new Map(),idn=new Map();for(const r of tr){const n=norm(r.accepted_name),v=Math.log(+r.value_excluding_documented_photographs);req(!tw.has(n)&&!idn.has(r.accepted_id),"duplicate width taxonomy");tw.set(n,v);idn.set(r.accepted_id,n)}
const cent=new Map([...gb([...tw.keys()],gen)].filter(([g,p])=>p.length>=2).map(([g,p])=>[g,mean(p.map(n=>tw.get(n)))]));
const mass=new Map(M.filter(r=>r.mass_method==="Reported"&&+r.mass_g>0).map(r=>[norm(r.species),Math.log(+r.mass_g)])),s1=new Map();for(const r of R){if(!(Number.isFinite(+r.BodyMass_g)&&+r.BodyMass_g>0))continue;let b=norm(r.bat),v=Math.log(+r.BodyMass_g);req(!s1.has(b)||Math.abs(s1.get(b)-v)<eps,"S1 mass conflict");s1.set(b,v)}
const discrep=new Set([...mass.keys()].filter(b=>s1.has(b)&&Math.abs(mass.get(b)-s1.get(b))>Math.log(1.5)));
const raw65=[];for(const r of R){let a=am.get(r.source_excel_row),g=gm.get(key(r["study.id"],r["net.id"])),st=sm.get(r["study.id"]);req(a&&g&&st&&a.bat===r.bat&&a.WCVP_plant_species_name===r.WCVP_plant_species_name,"exact join");const b=norm(r.bat);if(r.original_source_status!=="ORIGINAL_POSITIVE_UNAMBIGUOUS_CROSSWALK"||r.has_exact_original_positive_pair!=="True"||a.range_family!=="Phyllostomidae"||g.area_status!=="UNIQUE"||!mass.has(b))continue;
raw65.push({group:g.group,area:g.area,source:st.citation_identity_key||r["study.id"],study:r["study.id"],unit:key(r["study.id"],r["net.id"]),bat:b,plant:norm(r.WCVP_plant_species_name),status:a.admission_status})}
const raw63=O.filter(r=>mass.has(norm(r.bat))).map(r=>({group:r.group,area:r.area,source:r.reference_component,study:r.reference_component,unit:key(r.reference_component,r.SiteCode),bat:norm(r.bat),plant:idn.get(r.accepted_id)||norm(r.accepted_name),status:"B63"}));
const panels={B65_clean:raw65.filter(r=>r.status==="NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED"),B65_with_confirmed:raw65.filter(r=>["NO_CONFIRMED_PUBLICATION_MATCH_CAMPAIGN_UNVERIFIED","EXCLUDE_CONFIRMED_PUBLICATION_OVERLAP"].includes(r.status)),B63:raw63};
function count(d){return{links:d.length,bats:uniq(d.map(r=>r.bat)).length,plants:uniq(d.map(r=>r.plant)).length,sources:uniq(d.map(r=>r.source)).length,groups:uniq(d.map(r=>r.group)).length,units:uniq(d.map(r=>r.unit)).length}}
function choose(n,k){if(k<0||n<k)return 0;let x=1;for(let i=1;i<=k;i++)x*= (n-i+1)/i;return x}
function envelope(v,k){const x=v.slice().sort((a,b)=>a-b),n=x.length,den=choose(n,k);req(n>=k,"rarefaction");let L=0,U=0,lw=0,uw=0;for(let i=0;i<n;i++){let a=choose(n-i-1,k-1)/den,b=choose(i,k-1)/den;L+=a*x[i];U+=b*x[i];lw+=a;uw+=b}req(Math.abs(lw-1)<eps&&Math.abs(uw-1)<eps,"order weight");return{L,U,span:U-L,center:mean(x)}}
function prep(p,k,mode,whichMass,exclude){
let mt=whichMass==="S1"?s1:mass,d=panels[p].filter(r=>mt.has(r.bat)&&(!exclude||!discrep.has(r.bat))&&tw.has(r.plant)&&(mode==="raw"||cent.has(gen(r.plant))));
const units=[];for(const [u,rr] of gb(d,r=>r.unit)){req(uniq(rr.map(r=>r.group)).length===1&&uniq(rr.map(r=>r.source)).length===1,"unit identity");const B=[...gb(rr,r=>r.bat)].map(([b,z])=>({bat:b,plants:uniq(z.map(r=>r.plant)).sort()})).filter(b=>b.plants.length>=k).sort((a,b)=>a.bat.localeCompare(b.bat));if(B.length>=2)units.push({unit:u,group:rr[0].group,source:rr[0].source,study:rr[0].study,area:rr[0].area,B})}
return{units,mt,d}}
function rowsFrom(units,k,V,mt,mode){
let rr=[];for(const u of units){const B=u.B.map(b=>({...b,m:mt.get(b.bat),e:envelope(b.plants.map(p=>V.get(p)-(mode==="centered"?cent.get(gen(p)):0)),k)}));for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){let a=B[i],b=B[j];if(Math.abs(a.m-b.m)<eps)continue;let [l,s]=a.m>b.m?[a,b]:[b,a];rr.push({group:u.group,source:u.source,study:u.study,unit:u.unit,area:u.area,large:l.bat,small:s.bat,logMassRatio:l.m-s.m,nLarge:l.plants.length,nSmall:s.plants.length,largeL:l.e.L,smallL:s.e.L,largeU:l.e.U,smallU:s.e.U,L:l.e.L-s.e.L,U:l.e.U-s.e.U,span:l.e.span-s.e.span,center:l.e.center-s.e.center})}}
return rr}
function weights(r){const G=gb(r,x=>x.group);for(const [g,v] of G){const S=gb(v,x=>x.source);for(const [s,w] of S){const U=gb(w,x=>x.unit);for(const [u,z] of U)for(const r of z)r.w=1/G.size/S.size/U.size/z.length}}}
function stats(r){if(!r.length)return null;weights(r);const W=sum(r.map(x=>x.w)),den=sum(r.map(x=>x.w*x.logMassRatio**2));req(Math.abs(W-1)<eps&&den>0,"weight and mass support");return Object.fromEntries(["L","U","span","center"].map(k=>[k,{mean:sum(r.map(x=>x.w*x[k])),slope:sum(r.map(x=>x.w*x[k]*x.logMassRatio))/den,positiveWeight:sum(r.map(x=>x.w*(x[k]>eps?1:x[k]< -eps?0:.5)))}]))}
function support(r){const c={pairs:r.length,bats:uniq(r.flatMap(x=>[x.large,x.small])).length,sources:uniq(r.map(x=>x.source)).length,groups:uniq(r.map(x=>x.group)).length,units:uniq(r.map(x=>x.unit)).length};return{...c,pass:c.pairs>=20&&c.bats>=10&&c.sources>=10&&c.groups>=4}}
function assess(units,k,V,mt,mode,details=true){const r=rowsFrom(units,k,V,mt,mode),c=support(r),s=stats(r);if(!s)return{counts:c,status:"SUPPORT_STOP",rows:r};let group={},loo={},lob={};if(details){for(const g of uniq(r.map(x=>x.group))){group[g]=stats(r.filter(x=>x.group===g).map(x=>({...x})));loo[g]=stats(r.filter(x=>x.group!==g).map(x=>({...x})))}for(const b of uniq(r.flatMap(x=>[x.large,x.small])))lob[b]=stats(r.filter(x=>x.large!==b&&x.small!==b).map(x=>({...x})));}
const screen=details&&c.pass&&s.U.slope>eps&&s.span.slope>eps&&Object.values(loo).every(x=>x&&x.U.slope>eps&&x.span.slope>eps)&&Object.values(group).filter(x=>x.span.mean>eps).length*3>=2*c.groups;
req(Math.abs(s.span.slope-(s.U.slope-s.L.slope))<eps,"span closure");return{counts:c,status:c.pass?"DESCRIPTIVE_SUPPORT_PASS":"SUPPORT_STOP",summary:s,group,leaveGroup:loo,leaveBat:lob,screen,rows:r}}
let seed=6912083;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296};
function shuffle(a){let x=a.slice();for(let i=x.length-1;i>0;i--){let j=Math.floor(rand()*(i+1));[x[i],x[j]]=[x[j],x[i]]}return x}
function nullTest(units,k,mt,mode,kind,obs){
let ids=uniq(units.flatMap(u=>u.B.flatMap(b=>kind==="plant"?b.plants:[b.bat]))),sets=[...gb(ids,gen).values()].filter(a=>a.length>=2),mov=sets.flat().length;if(!obs.counts.pass||(kind==="mass"&&(sets.length<3||mov<10))||!sets.length)return{status:"SUPPORT_STOP",exchangeableGenera:sets.length,movable:mov};
const vals=[];for(let t=0;t<1999;t++){let V=new Map(tw),m=new Map(mt);const z=kind==="plant"?V:m;for(const ids of sets){const v=shuffle(ids.map(x=>z.get(x)));ids.forEach((x,i)=>z.set(x,v[i]))}const ss=assess(units,k,V,m,mode,false);vals.push(ss.summary.span.slope)}
const v=obs.summary.span.slope,sorted=vals.slice().sort((a,b)=>a-b);return{status:"COMPUTED",exchangeableGenera:sets.length,movable:mov,draws:vals.length,mean:mean(vals),interval:[sorted[49],sorted[1949]],upperRank:(1+vals.filter(x=>x>=v-eps).length)/2000,observed:v}}
const arms=[],pred=[];
function add(p,k,mode,whichMass="reported",exclude=false,runNull=false){let {units,mt,d}=prep(p,k,mode,whichMass,exclude);const effMode=mode==="matched_raw"?"raw":mode,obs=assess(units,k,tw,mt,effMode,true),id=arms.length;
if(runNull)obs.null=mode==="centered"?nullTest(units,k,mt,effMode,"plant",obs):nullTest(units,k,mt,effMode,"mass",obs);
pred.push(...obs.rows.map(r=>({arm:id,...r})));delete obs.rows;arms.push({panel:p,k,mode,whichMass,exclude,traitMatched:count(d),...obs})}
for(const p of Object.keys(panels)){add(p,3,"raw","reported",false,p==="B65_clean");add(p,3,"matched_raw");add(p,3,"centered","reported",false,p==="B65_clean");}
add("B65_clean",2,"raw");add("B65_clean",4,"raw");add("B65_clean",3,"raw","S1");add("B65_clean",3,"raw","reported",true);add("B65_clean",2,"centered");add("B65_clean",4,"centered");
return{inventory:{fruitWidths:tw.size,genusReferenceTaxa:[...tw.keys()].filter(p=>cent.has(gen(p))).length,genusReferences:cent.size,reportedMass:mass.size,discrepancies:[...discrep].map(b=>({bat:b,reported:Math.exp(mass.get(b)),S1:Math.exp(s1.get(b))})),panels:Object.fromEntries(Object.entries(panels).map(([p,d])=>[p,{all:count(d),width:count(d.filter(r=>tw.has(r.plant)))}]))},arms,pairs:pred}
}
console.log(JSON.stringify({stage:'VRA6',sources,...analyse(...b.map(x=>x.toString('utf8')))},null,2));
