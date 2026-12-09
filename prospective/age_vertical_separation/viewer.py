"""Create a self-contained two-layer interactive geographic view of the NetCDF."""
from pathlib import Path
import base64,json
import numpy as np
from netCDF4 import Dataset

ROOT=Path(__file__).resolve().parent
with Dataset(ROOT/"bat_divergence_layer_sdm.nc") as f:
    species=f["species"][:].tolist()
    h=f["horizontal_suitability"][:].filled(np.nan)
    q=f["upper_fraction"][:].filled(np.nan)
    lat=f["lat"][:,0].tolist();lon=f["lon"][0,:].tolist()
data=[]
for i,s in enumerate(species):
    ids=np.flatnonzero(np.isfinite(h[i]))
    values=np.column_stack([ids,*(np.rint(10000*v.ravel()[ids]) for v in [h[i],*q[:,i]])]).astype("<u2")
    data.append(base64.b64encode(values.tobytes()).decode())
payload=json.dumps(dict(species=species,lat=lat,lon=lon,rows=data),separators=(",",":"))
template=r'''<!doctype html>
<html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>コウモリの立体SDM｜森林の上下層</title>
<style>
*{box-sizing:border-box}body{margin:0;background:#f3f5f3;color:#173b37;font:15px/1.58 system-ui,"Yu Gothic UI",sans-serif}
main{max-width:1240px;margin:auto;padding:24px}h1{margin:0 0 5px;font-size:clamp(22px,3vw,37px)}p{margin:0 0 16px}section{background:white;border:1px solid #d3dfd9;border-radius:9px;padding:15px}nav{display:flex;gap:14px;align-items:end;flex-wrap:wrap;padding:0 0 12px}
label{display:grid;gap:3px;font-size:13px}select,input{font:inherit;min-height:34px;color:#143a32}select{background:#fff;border:1px solid #9db3a9;border-radius:4px;padding:3px 6px}svg{display:block;width:100%;height:auto;background:#f8faf8;border-radius:4px}
.foot{display:flex;flex-wrap:wrap;justify-content:space-between;gap:8px;align-items:center;margin-top:9px}.legend{display:inline-block;width:118px;height:12px;vertical-align:middle;background:linear-gradient(90deg,#e5efe8,#91c2a3,#2c866e,#07565c,#19394c)}output{font-variant-numeric:tabular-nums;font-size:13px}.note{margin:12px 0 0;color:#526b61;font-size:13px}.cell:hover{stroke:#d58312;stroke-width:2}text{font-family:system-ui,"Yu Gothic UI",sans-serif;fill:#28473d;font-size:13px}
</style><main><h1>コウモリは森林のどの層を使うか</h1><p>新熱帯71種の捕獲記録から推定した、上層・下層の相対適性</p>
<section><nav><label>種<select id="sp"></select></label><label>系統の扱い<select id="mo"><option>種ごとに独立</option><option selected>分岐年代に比例（BM）</option><option>近縁種の類似が飽和（10 Ma）</option></select></label>
<label>表示<select id="ly"><option>上下を立体表示</option><option>上層を平面表示</option><option>下層を平面表示</option></select></label><label>立体図の向き<input id="rot" type="range" min="-65" max="65" value="-23"></label></nav>
<svg id="plot" viewBox="0 0 1080 540" role="img" aria-label="コウモリの種別・層別の適性地図"></svg>
<div class="foot"><span>相対適性　0 <i class="legend"></i> 1</span><output id="info" aria-live="polite"></output></div></section>
<p class="note">各格子は約96.5 km。上下は調査で区別された層で、共通のメートル高度は割り当てていません。上下の適性の和は同じ格子の水平適性です。空白は予測対象外。セルに触れると緯度・経度と上層への配分を表示します。</p></main>
<script id="payload" type="application/json">PAYLOAD</script><script>
const d=JSON.parse(document.getElementById("payload").textContent), $=id=>document.getElementById(id);
const sp=$("sp"), mo=$("mo"), ly=$("ly"), rot=$("rot"), svg=$("plot"), info=$("info");
const names=d.species.map(s=>s[0].toUpperCase()+s.slice(1).replaceAll("_"," "));
names.forEach((s,i)=>sp.add(new Option(s,i)));sp.value=String(Math.max(0,d.species.indexOf("artibeus_lituratus")));
const col=[[229,239,232],[145,194,163],[44,134,110],[7,86,92],[25,57,76]];
function color(v){let t=Math.max(0,Math.min(3.99999,v*4)),k=Math.floor(t);return "rgb("+col[k].map((x,j)=>Math.round(x+(col[k+1][j]-x)*(t-k))).join(",")+")";}
let cells=[],summary="";
function render(){const i=Number(sp.value), a=Number(rot.value)*Math.PI/180, flat=ly.selectedIndex>0,which=ly.selectedIndex===1?1:0, nr=d.lat.length,nc=d.lon.length;
 const buf=Uint8Array.from(atob(d.rows[i]),s=>s.charCodeAt(0));const vals=new DataView(buf.buffer);cells=[];
 for(let j=0;j<buf.length;j+=10){const id=vals.getUint16(j,true),h=vals.getUint16(j+2,true)/10000,q=vals.getUint16(j+4+2*mo.selectedIndex,true)/10000;
 cells.push({r:Math.floor(id/nc),c:id%nc,h,q});}
 summary=names[i]+"　"+cells.length+" 格子";info.textContent=summary;rot.disabled=flat;
 const proj=(r,c,z)=>{let x=c-(nc-1)/2,y=r-(nr-1)/2;
 if(flat)return[535+x*10.5,265+y*10.5];return[535+12.4*(x*Math.cos(a)-y*Math.sin(a)),375+4.7*(x*Math.sin(a)+y*Math.cos(a))-213*z];};
 const grid=(r,c,z)=>[[r-.495,c-.495],[r-.495,c+.495],[r+.495,c+.495],[r+.495,c-.495]].map(p=>proj(...p,z).map(v=>v.toFixed(2)).join(",")).join(" ");
 let html="";const layers=flat?[which]:[0,1];
 for(const z of layers){const rect=[[-.5,-.5],[-.5,nc-.5],[nr-.5,nc-.5],[nr-.5,-.5]].map(p=>proj(...p,z).join(",")).join(" ");
 html+='<polygon points="'+rect+'" fill="none" stroke="#bfcfc6" stroke-dasharray="4,5"/>';
 cells.forEach((v,k)=>{const val=v.h*(z?v.q:1-v.q);html+='<polygon class="cell" data-k="'+k+'" data-z="'+z+'" points="'+grid(v.r,v.c,z)+'" fill="'+color(val)+'"/>';});
 const anchor=flat?[110,55]:[90,z?119:351];html+='<text x="'+anchor[0]+'" y="'+anchor[1]+'" style="font-size:19px;font-weight:bold">'+(z?"上層":"下層")+'</text>';}
 const z=layers.at(-1);for(const [rr,cc,label] of [[0,(nc-1)/2,"北"],[(nr-1)/2,0,"西"],[(nr-1)/2,nc-1,"東"]]){const [px,py]=proj(rr,cc,z);html+='<text x="'+(px+(label==="西"?-24:7))+'" y="'+(py+(label==="北"?-8:0))+'">'+label+'</text>';}
 svg.innerHTML=html;svg.setAttribute("aria-label",summary+"、"+mo.selectedOptions[0].text+"、"+ly.selectedOptions[0].text);}
function inspect(ev){const el=ev.target.closest(".cell");if(!el)return;let v=cells[Number(el.dataset.k)],z=Number(el.dataset.z);
 info.textContent=names[Number(sp.value)]+"　緯度 "+d.lat[v.r].toFixed(1)+"°　経度 "+d.lon[v.c].toFixed(1)+"°　"+(z?"上層":"下層")+"適性 "+(v.h*(z?v.q:1-v.q)).toFixed(3)+"　上層への配分 "+(100*v.q).toFixed(1)+"%";}
svg.addEventListener("pointerover",inspect);svg.addEventListener("click",inspect);svg.addEventListener("pointerleave",()=>{info.textContent=summary;});
for(const el of [sp,mo,ly])el.addEventListener("change",render);rot.addEventListener("input",render);render();
</script></html>'''
(ROOT/"立体SDM.html").write_text(template.replace("PAYLOAD",payload),encoding="utf-8")
