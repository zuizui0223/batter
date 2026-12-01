const fs=require('fs');
const path=require('path');
function analyse(receipt) {
  const rows = receipt.output.species;
  const genera = [...new Set(rows.map(r=>r.genus))].sort();
  const mean = a=>a.reduce((s,x)=>s+x,0)/a.length;
  const wmean=(arr,key,w)=>arr.reduce((s,r,i)=>s+w[i]*r[key],0)/w.reduce((s,x)=>s+x,0);
  const results={};
  for (const [source,target] of [["forest_logratio","riparian_logratio"],["riparian_logratio","forest_logratio"]]){
    const dir=source.split("_")[0]+"_to_"+target.split("_")[0];
    const pred=[];
    for (const g of genera) {
      const train=rows.filter(r=>r.genus!==g), test=rows.filter(r=>r.genus===g);
      const w=train.map(r=>1/train.filter(z=>z.genus===r.genus).length);
      const xbar=wmean(train,source,w), ybar=wmean(train,target,w);
      const b=train.reduce((s,r,i)=>s+w[i]*(r[source]-xbar)*(r[target]-ybar),0)/train.reduce((s,r,i)=>s+w[i]*(r[source]-xbar)**2,0);
      for (const r of test) {
        const group=train.filter(z=>z.guild===r.guild);
        if(!group.length)throw new Error("Missing guild");
        const gw=group.map(z=>1/train.filter(a=>a.genus===z.genus).length);
        const gx=wmean(group,source,gw),gy=wmean(group,target,gw);
        pred.push({species:r.species,genus:g,guild:r.guild,y:r[target],B:ybar,S:r[source]+ybar-xbar,L:ybar+b*(r[source]-xbar),G:gy,GS:r[source]+gy-gx,slope:b});
      }
    }
    const models=["B","S","L","G","GS"];
    const byGenus={};
    for(const g of genera){
      const z=pred.filter(r=>r.genus===g);
      byGenus[g]=Object.fromEntries(models.map(m=>[m,mean(z.map(r=>(r[m]-r.y)**2))]));
    }
    const mse=Object.fromEntries(models.map(m=>[m,mean(genera.map(g=>byGenus[g][m]))]));
    results[dir]={n:rows.length,genera:genera.length,mse,improvement_vs_B:Object.fromEntries(models.map(m=>[m,100*(1-mse[m]/mse.B)])),improvement_vs_G:Object.fromEntries(models.map(m=>[m,100*(1-mse[m]/mse.G)])),genus_mse:byGenus,predictions:pred};
  }
  return {design:"TRANSFER_DESIGN.md",status:"EXPLORATORY_PUBLISHED_AGGREGATE_ONLY",results};
}
const input=JSON.parse(fs.readFileSync(path.join(__dirname,'receipt.json'),'utf8'));
console.log(JSON.stringify(analyse(input),null,2));
