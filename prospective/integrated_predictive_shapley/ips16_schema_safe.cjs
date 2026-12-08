function run(dietText,vocText,treeText,dropDuplicate=false){
 const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length,dot=(a,b)=>sum(a.map((v,i)=>v*b[i])),sq=a=>dot(a,a),sd=a=>Math.sqrt(mean(a.map(v=>(v-mean(a))**2)));
 let checks=0,maxErr=0,fits=0;
 function ck(a,b,tol=1e-8){let e=Math.abs(a-b);checks++;maxErr=Math.max(maxErr,e);if(!Number.isFinite(e)||e>tol)throw Error("check "+a+" != "+b);}
 function csv(s){let a=[],r=[],x="",q=false;for(let i=0;i<s.length;i++){let c=s[i];if(q){if(c==='"'&&s[i+1]==='"'){x+='"';i++;}else if(c==='"')q=false;else x+=c;}else if(c==='"')q=true;else if(c===","){r.push(x);x="";}else if(c==="\n"){r.push(x.replace(/\r$/,""));a.push(r);r=[];x="";}else x+=c;}if(x||r.length){r.push(x.replace(/\r$/,""));a.push(r);}if(q)throw Error("unterminated CSV");let h=a.shift();if(a.some(x=>x.length!==h.length))throw Error("csv schema");return {h,rows:a};}
 let d=csv(dietText),v=csv(vocText),bats=["Carollia_sowelli","Carollia_castanea","Carollia_perspicillata"];
 if(d.h.join(",")!==["Species",...bats].join(",")||v.h.slice(0,5).join(",")!=="Species,abundance_salazar,total_emission,num_vocs,shannon"||v.h.length!==254||d.rows.length!==22||v.rows.length!==22)throw Error("schema");
 function num(x){if(x==="NA"||x==="")return null;let z=Number(x);if(!Number.isFinite(z)||z<0)throw Error("invalid nonnegative field "+x);return z;}
 if(v.h[156]!=="2-Propenoic acid, 3-phenyl-, ethyl ester"||v.h[211]!==v.h[156]||new Set(v.h).size!==253||new Set(d.h).size!==4)throw Error("unexpected duplicate columns");
 let diet=new Map(d.rows.map(r=>[r[0],r.slice(1).map(num)]));if(diet.size!==22)throw Error("diet duplicate");
 let rows=v.rows.map(r=>{let raw=r.slice(5).filter((_,i)=>!dropDuplicate||![151,206].includes(i)).map(num),a=num(r[1]),emit=num(r[2]),voc=num(r[3]),sh=num(r[4]),y=diet.get(r[0]);if(raw.includes(null)||[emit,voc,sh].includes(null)||!y||y.includes(null)||y.some(x=>x>100)||!(sum(raw)>0))throw Error("row support "+r[0]);return {species:r[0],abundance:a,summary:[Math.log1p(emit),Math.log1p(voc),sh],raw,hell:raw.map(x=>Math.sqrt(x/sum(raw))),p:y};}).sort((a,b)=>a.species.localeCompare(b.species));
 if(new Set(rows.map(x=>x.species)).size!==22)throw Error("VOC duplicate");rows.forEach(r=>ck(sq(r.hell),1));
 // Parse the supplied branch-length tree, retain exact tip names and root-to-tip paths.
 let t=treeText.trim(),i=0,nodeId=0;
 function label(){let start=i;while(i<t.length&&!":,();".includes(t[i]))i++;return t.slice(start,i).trim();}
 function node(){let children=[],name="";if(t[i]==="("){i++;children.push(node());while(t[i]===","){i++;children.push(node());}if(t[i++]!==")")throw Error("newick )");name=label();}else{name=label();if(!name)throw Error("tip name");}let len=0;if(t[i]===":"){i++;let start=i;while(i<t.length&&!",();".includes(t[i]))i++;len=Number(t.slice(start,i));if(!Number.isFinite(len)||len<0)throw Error("branch");}return{id:nodeId++,name,len,children};}
 let tree=node();if(t[i++]!==";"||i!==t.length)throw Error("newick end");
 const tips=new Map,clades=new Map;
 function walk(n,path=[],depth=0,clade=null){n.depth=depth+n.len;n.path=[...path,n];let k=clade??(n.depth>=45||!n.children.length?n.id:null);if(n.children.length){n.children.forEach(c=>walk(c,n.path,n.depth,k));}else{if(tips.has(n.name))throw Error("duplicate tip");tips.set(n.name,n);clades.set(n.name,k);}}
 walk(tree);if(tips.size!==22||rows.some(r=>!tips.has(r.species)))throw Error("tree roster");
 const pk=(a,b)=>{let x=tips.get(a.species),y=tips.get(b.species),m=0;for(let j=0;j<Math.min(x.path.length,y.path.length)&&x.path[j].id===y.path[j].id;j++)m=x.path[j].depth;return m/Math.sqrt(x.depth*y.depth);};
 for(const a of rows){ck(pk(a,a),1);for(const b of rows){ck(pk(a,b),pk(b,a));if(pk(a,b)<0||pk(a,b)>1+1e-12)throw Error("K range");}}
 function solve(A,b){A=A.map((r,i)=>[...r,...b[i]]);let n=b.length,q=b[0].length;for(let k=0;k<n;k++){let j=k;for(let i=k+1;i<n;i++)if(Math.abs(A[i][k])>Math.abs(A[j][k]))j=i;[A[k],A[j]]=[A[j],A[k]];if(Math.abs(A[k][k])<1e-14)throw Error("singular");for(let i=k+1;i<n;i++){let u=A[i][k]/A[k][k];for(let j=k;j<n+q;j++)A[i][j]-=u*A[k][j];}}let x=Array.from({length:n},()=>Array(q).fill(0));for(let i=n-1;i>=0;i--)for(let c=0;c<q;c++){let z=A[i][n+c];for(let j=i+1;j<n;j++)z-=A[i][j]*x[j][c];x[i][c]=z/A[i][i];}return x;}
 const models=["I","P","A","V","C","VC"];
 const transforms={log1p:x=>Math.log1p(x),asinh:x=>Math.asinh(x),raw:x=>x/10};
 const rosters={named_abundance:rows.filter(r=>r.species!=="Piper_spD"&&r.abundance!==null),literal_abundance:rows.filter(r=>r.abundance!==null),named_no_abundance:rows.filter(r=>r.species!=="Piper_spD"),literal_no_abundance:rows};
 if(Object.values(rosters).map(x=>x.length).join(",")!=="18,19,21,22")throw Error("roster sizes");
 function zfeatures(tr,all,get){let tx=tr.map(get),dim=tx[0].length,mu=Array.from({length:dim},(_,j)=>mean(tx.map(x=>x[j]))),s=Array.from({length:dim},(_,j)=>sd(tx.map(x=>x[j])));return new Map(all.map(r=>[r.species,get(r).map((x,j)=>s[j]>1e-12?(x-mu[j])/s[j]:0)]));}
 function fold(tr,te,lambda,transform,abundance){
   const all=[...tr,...te],Y=tr.map(r=>r.p.map(transform)),n=tr.length,V=zfeatures(tr,all,r=>r.summary),A=abundance?zfeatures(tr,all,r=>[Math.log1p(r.abundance)]):null;
   let mu=Array.from({length:dropDuplicate?247:249},(_,j)=>mean(tr.map(r=>r.hell[j]))),cent=new Map(all.map(r=>[r.species,r.hell.map((x,j)=>x-mu[j])])),sc=mean(tr.map(r=>sq(cent.get(r.species))));
   if(!(sc>1e-12))throw Error("constant composition");
   const K=(a,b,m)=>{if(m==="I")return 0;let z=pk(a,b);if(abundance&&m!=="P")z+=dot(A.get(a.species),A.get(b.species));if(m==="V"||m==="VC")z+=dot(V.get(a.species),V.get(b.species))/3;if(m==="C"||m==="VC")z+=dot(cent.get(a.species),cent.get(b.species))/sc;return z;};
   const predictions=te.map(r=>({species:r.species,observed:r.p.map(transform),original_percent:r.p,clade:clades.get(r.species),pred:{}}));
   for(const m of models){const M=tr.map((a,j)=>[...tr.map((b,k)=>K(a,b,m)+(j===k?lambda:0)),1]);M.push([...Array(n).fill(1),0]);const rhs=[...Y,[0,0,0]],co=solve(M,rhs);
    for(let j=0;j<n+1;j++)for(let c=0;c<3;c++)ck(dot(M[j],co.map(x=>x[c])),rhs[j][c],1e-7);fits++;
    for(let j=0;j<te.length;j++){let r=te[j],pred=Array.from({length:3},(_,c)=>co[n][c]+sum(tr.map((x,i)=>K(r,x,m)*co[i][c])));if(!pred.every(Number.isFinite))throw Error("nonfinite");predictions[j].pred[m]=pred;}
   }
   // The deployable common-response model retains donor species intercept differences only.
   for(const r of predictions){let c=r.pred.I.map(x=>x-mean(r.pred.I));r.pred.VCcommon=c.map(x=>mean(r.pred.VC)+x);r.pred.Acommon=c.map(x=>mean(r.pred.A)+x);}
   return predictions;
 }
 const sign=x=>Math.abs(x)<1e-10?0:Math.sign(x),agree=(x,y)=>sign(x)===0||sign(y)===0?.5:+(sign(x)===sign(y));
 function score(r,m){let p=r.pred[m],o=r.observed,e=o.map((x,i)=>x-p[i]),mu=mean(e),c=e.map(x=>x-mu),total=mean(e.map(x=>x*x)),cm=mu*mu,ctr=mean(c.map(x=>x*x));ck(total,cm+ctr);return{total_mse:total,total_mae:mean(e.map(Math.abs)),common_mse:cm,common_mae:Math.abs(mu),center_mse:ctr,center_mae:mean(c.map(Math.abs)),rank:mean([[0,1],[0,2],[1,2]].map(([i,j])=>agree(o[i]-o[j],p[i]-p[j])))};}
 function summarize(ledger){let ms=[...models,"VCcommon","Acommon"],metrics=["total_mse","total_mae","common_mse","common_mae","center_mse","center_mae","rank"];let ls=ledger.map(r=>({species:r.species,score:Object.fromEntries(ms.map(m=>[m,score(r,m)]))}));let scores=Object.fromEntries(ms.map(m=>[m,Object.fromEntries(metrics.map(k=>[k,mean(ls.map(r=>r.score[m][k]))]))]));for(const m of ms)ck(scores[m].total_mse,scores[m].common_mse+scores[m].center_mse);
  let positives=ledger.map((r,i)=>r.original_percent.some(x=>x>0)?i:-1).filter(i=>i>=0);
  let rankPositive=Object.fromEntries(ms.map(m=>[m,mean(positives.map(i=>ls[i].score[m].rank))]));
  let contrasts={};for(const [a,b] of [["I","P"],["P","A"],["A","V"],["A","C"],["A","VC"],["V","VC"],["C","VC"],["VCcommon","VC"],["Acommon","A"]]){contrasts[a+"->"+b]={};for(const k of ["common","center","total"]){let d=ls.map(r=>r.score[a][k+"_mse"]-r.score[b][k+"_mse"]),g=mean(d),mae=scores[a][k+"_mae"]-scores[b][k+"_mae"],del=d.map((x,i)=>(sum(d)-x)/(d.length-1)),idx=d.reduce((j,x,i)=>x>d[j]?i:j,0);ck(g,scores[a][k+"_mse"]-scores[b][k+"_mse"]);contrasts[a+"->"+b][k]={gain:g,relative:scores[a][k+"_mse"]?g/scores[a][k+"_mse"]:null,mae_gain:mae,positive:d.filter(x=>x>1e-12).length,n:d.length,min_omit:Math.min(...del),max_omit:Math.max(...del),largest_positive_plant:ls[idx].species,largest_positive_gain:d[idx],gate:g>0&&mae>0&&d.filter(x=>x>1e-12).length>d.length/2&&Math.min(...del)>0};}}
  return{scores,rankPositive,contrasts,perPlant:ls};
 }
 const results={};
 for(const [rname,panel] of Object.entries(rosters))for(const scheme of ["plant","clade"]){
  const blocks=new Map;for(const r of panel){const k=scheme==="plant"?r.species:String(clades.get(r.species));if(!blocks.has(k))blocks.set(k,[]);blocks.get(k).push(r);}
  let support=[...blocks.values()].map(a=>a.map(x=>x.species));if(blocks.size<3||Math.min(...support.map(a=>panel.length-a.length))<10){results[rname+"|"+scheme]={status:"support_stop",support};continue;}
  for(const [trname,trans] of Object.entries(transforms))for(const lam of [.1,1,10]){
    let ledger=[];for(const [k,te] of blocks){const held=new Set(te.map(r=>r.species)),tr=panel.filter(r=>!held.has(r.species));ledger.push(...fold(tr,te,lam,trans,rname.endsWith("_abundance")&&!rname.endsWith("no_abundance")));}
    if(ledger.length!==panel.length||new Set(ledger.map(x=>x.species)).size!==panel.length)throw Error("holdout");results[[rname,scheme,trname,lam].join("|")]={status:"scored",n:panel.length,support,ledger,...summarize(ledger)};
  }
 }
 return {protocol:"43555c122cfa61b07193145e00edd9887c3e2484",bats,source:{plants:rows.length,compounds:dropDuplicate?247:249,missing_abundance:rows.filter(r=>r.abundance===null).map(r=>r.species),rosters:Object.fromEntries(Object.entries(rosters).map(([k,r])=>[k,r.map(x=>x.species)])),tree_depth_range:[Math.min(...rows.map(r=>tips.get(r.species).depth)),Math.max(...rows.map(r=>tips.get(r.species).depth))]},audit:{checks,maxErr,fits},results};
}
if(require.main===module){const fs=require("fs"),crypto=require("crypto");const pins=["dea618ee4822a3ae543bff40fe55977764d64d21","3933576490d99a8c354bf3deade8e4e89f417253","fb0b3b43355fd571b704310203faf31d08707843"];const a=process.argv.slice(2,5).map((p,i)=>{const b=fs.readFileSync(p);if(crypto.createHash("sha1").update(Buffer.from("blob "+b.length+"\0")).update(b).digest("hex")!==pins[i])throw Error("source blob");return b.toString("utf8");});fs.writeFileSync(process.argv[5],JSON.stringify(run(...a,process.argv.includes('--drop-duplicate')),null,2));}
module.exports=run;
