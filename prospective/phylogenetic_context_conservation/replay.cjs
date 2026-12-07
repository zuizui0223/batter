// Node 22+, run with the pinned source CSV and NPZ, e.g.
// node replay.cjs field_inventory.csv node_ages.npz capture primary out.json
const fs=require('fs'), crypto=require('crypto');
const {b64,unzip,npy,models}=require('../guild_context_independent_audit/exploratory_reml.cjs');
const {prepare,trees,run}=require('./pcc1.cjs');
const {matched}=require('./matched.cjs');
const [csv,npz,method,scenario,out]=process.argv.slice(2);
if(!out||!['capture','acoustic'].includes(method))throw Error('usage');
const source=fs.readFileSync(csv),tree=fs.readFileSync(npz);
function blob(b){return crypto.createHash('sha1').update(Buffer.from('blob '+b.length+'\0')).update(b).digest('hex')}
if(blob(source)!=='e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d'||blob(tree)!=='f94a6f2547711512d8191e69861d331936bfc12a')throw Error('source hashes');
const z=Object.fromEntries(Object.entries(unzip(Uint8Array.from(tree))).map(([k,v])=>[k,npy(v)])),t=trees(z);
const specs={primary:[5,30],min10:[10,30],cap100:[5,100],uncapped:[5,Infinity],matched5:[5,30],matched10:[10,30]};
if(!Object.hasOwn(specs,scenario))throw Error('scenario');
const [minimum,cap]=specs[scenario],rows=prepare(source.toString('utf8'),t.names,method,minimum,cap);
const result=scenario.startsWith('matched')?matched(rows,t.K,t.ks):run(rows,t.K,models);
fs.writeFileSync(out,JSON.stringify({method,scenario,minimum,cap:Number.isFinite(cap)?cap:'uncapped',source:blob(source),tree_source:blob(tree),...result},null,2)+'\n',{flag:'wx'});
