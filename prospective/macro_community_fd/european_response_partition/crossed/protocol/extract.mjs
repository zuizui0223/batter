/** Decode only observation-matching fields; raw files and cached records are local. */
import { createHash } from 'node:crypto';
import fs from 'node:fs/promises';
import { createWriteStream } from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { createGzip, zstdDecompressSync } from 'node:zlib';
import { Readable } from 'node:stream';
import { pipeline } from 'node:stream/promises';

const {asyncBufferFromFile,parquetReadObjects}=await import(process.env.HYPARQUET_ENTRY || 'hyparquet');
const raw=path.join(path.dirname(fileURLToPath(import.meta.url)),'raw');
const hash=b=>createHash('sha256').update(b).digest('hex');
const manifest=await fs.readFile(path.join(raw,'checkpoint.json'));
if(hash(manifest)!=='0071a731cd65bf68db09d514a9107572e16b738ccfc52d9b4edb908ca56293b9') throw Error('Wrong manifest');
const parts=JSON.parse(manifest);
const seen=new Set(), blank=new Set(['','na','n/a','null','unknown','not recorded','not available','none']);
const cols=['gbifid','species','specieskey','datasetkey','eventdate','license','decimallongitude','decimallatitude','basisofrecord','samplingprotocol','occurrenceremarks','behavior'];
const clean=v=>String(v??'').trim().toLowerCase();
const normalize=v=>clean(v).normalize('NFKC').replace(/\s+/g,' ');
const roost=/\b(roost|roosting|roost count|hibernaculum|hibernation|winter census|maternity colony|emergence count|cave count|bat box check|bat box inspection)\b/;
let totalRoost=0;
async function* records(){
 for(const p of parts){
  const location=path.join(raw,'subsets',p.file);
  if(hash(await fs.readFile(location))!==p.sha256) throw Error('Raw subset digest');
  if(p.rows===0) continue;
  const rows=await parquetReadObjects({file:await asyncBufferFromFile(location),columns:cols,compressors:{ZSTD:zstdDecompressSync}});
  if(rows.length!==p.rows) throw Error('Wrong subset length');
  for(const r of rows){
   const k=String(r.gbifid);
   if(seen.has(k)) throw Error('Duplicated GBIF record');
   seen.add(k);
   const screen=roost.test([r.samplingprotocol,r.occurrenceremarks,r.behavior].map(clean).join(' '));
   if(screen) totalRoost++;
   const protocol=normalize(r.samplingprotocol);
   yield JSON.stringify([r.species,String(r.specieskey),r.datasetkey,String(r.eventdate).slice(0,4),r.license,
    r.decimallongitude,r.decimallatitude,r.basisofrecord,blank.has(protocol)?'':hash(protocol),Number(screen)])+'\n';
  }
 }
 if(seen.size!==219960||totalRoost!==684) throw Error('Historical record total mismatch');
}
await pipeline(Readable.from(records()),createGzip(),createWriteStream(path.join(raw,'coded.jsonl.gz')));
console.log('Verified distinct records',seen.size,'roost flags',totalRoost);
