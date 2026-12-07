// From repo root: node prospective/batter_vertical_db/reversal_v4/independent_audit_20261207/neobat_build_ledger.mjs /path/to/NeoBat_Interactions/Data > ledger_check.csv
// Inputs credited to Florez-Montero et al. (2022), DOI 10.1002/ecy.3640, CC BY 4.0.
import fs from 'node:fs';
import path from 'node:path';
import crypto from 'node:crypto';
const folder=process.argv[2]; if(!folder)throw Error('provide NeoBat Data directory');
const names=["NeoBat_Interactions_Records.csv","NeoBat_Interactions_Sites.csv","NeoBat_Interactions_References.csv"], blobs=["71f179a152a262d7a98d7bb4e633cf136bc39f98","f9672a8b5542b8f4ecd3434ca798756f865df541","9061aa7a2b2f44a1aa23273a87cba6183af823b1"];
const inputs=names.map((p,i)=>{const b=fs.readFileSync(path.join(folder,p));if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+b.length+'\0'),b])).digest('hex')!==blobs[i])throw Error('source mismatch '+p);return b.toString('utf8')});
function build(inputs){
function parse(s){let rows=[],row=[],f="",quote=false;for(let i=0;i<s.length;i++){let c=s[i];if(quote){if(c==='"'){if(s[i+1]==='"'){f+='"';i++}else quote=false}else f+=c}else if(c==='"')quote=true;else if(c===","){row.push(f);f=""}else if(c==="\n"){row.push(f.replace(/\r$/,""));rows.push(row);row=[];f=""}else f+=c}if(f||row.length){row.push(f);rows.push(row)}let k=rows.shift();return rows.filter(x=>x.length>1).map(x=>{if(x.length!==k.length)throw Error("width "+x.length);return Object.fromEntries(k.map((v,i)=>[v,x[i]]))})}
const [R,S,F]=inputs.map(parse);if(R.length!==2571||new Set(R.map(x=>x.IDCode)).size!==R.length||S.length!==200||F.length!==169)throw Error("source dimensions");
const norm=s=>s.trim().toLowerCase().replaceAll(" ","_"),syn=s=>({artibeus_cinereus:"dermanura_cinerea",artibeus_gnomus:"dermanura_gnoma"}[s]||s);
const country=new Set(["Brazil","Colombia","Peru","French Guiana","Mexico"]),badrefs=new Set(S.filter(x=>country.has(x.Country)).map(x=>x.RefCode)),site=new Map(S.map(x=>[x.SiteCode,x])),refs=new Set(F.map(x=>x.RefCode));
let ledger=[],keys=new Set();for(const x of R){if(!site.has(x.SiteCode)||!refs.has(x.RefCode)||site.get(x.SiteCode).RefCode!==x.RefCode)throw Error("join");let sp=syn(norm(x.CurrentBatSpecies));if(x.Interaction!=="Frugivory"||!["Tree","Shrub"].includes(x.LifeForm)||!/^[a-z]+_[a-z]+$/.test(sp))continue;let key=[sp,x.RefCode,x.SiteCode,x.CurrentPlantSpecies,x.LifeForm].join("|");if(keys.has(key))continue;keys.add(key);ledger.push({id:x.IDCode,site:x.SiteCode,ref:x.RefCode,country:site.get(x.SiteCode).Country,sp,original:x.CurrentBatSpecies,plant:x.CurrentPlantSpecies,genus:x.PlantGenus,form:x.LifeForm,external:badrefs.has(x.RefCode)?0:1})}
const q=s=>'"'+String(s).replaceAll('"','""')+'"';const columns=Object.keys(ledger[0]);return columns.join(",")+"\n"+ledger.map(x=>columns.map(k=>q(x[k])).join(",")).join("\n")+"\n";
}
const ledger=build(inputs); if(crypto.createHash('sha1').update(Buffer.concat([Buffer.from('blob '+Buffer.byteLength(ledger)+'\0'),Buffer.from(ledger)])).digest('hex')!=='99d0639d33c3161e7b46192abae760316818639c')throw Error('output ledger mismatch');process.stdout.write(ledger);
