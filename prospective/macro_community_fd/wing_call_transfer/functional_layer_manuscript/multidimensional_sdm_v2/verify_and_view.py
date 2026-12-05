"""Independent MD2 output audit, and offline viewer with selectable horizontal models."""
from pathlib import Path
import sys, json, hashlib, zipfile, base64
import numpy as np
import pandas as pd
from netCDF4 import Dataset
p=Path(sys.argv[1]);o=Path(sys.argv[2]);o.mkdir(exist_ok=True)
def sh(x):return hashlib.sha256(x).hexdigest()
assert sh(p.read_bytes())=="3fa0ff5d536587fa9d8359a76b2e4467cb09e561e30fff1128a8271cbaf28fc0"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    m={Path(n).name:n for n in z.namelist() if not n.endswith("/")}
    r=json.loads(z.read(m["result.json"]))
    b=z.read(m["multidimensional_sdm_v2.nc"]);assert sh(b)==r["netcdf_sha256"]
    path=o/"temporary.nc";path.write_bytes(b)
    scores=pd.read_csv(z.open(m["fold_scores.csv"]))
    held=pd.read_csv(z.open(m["primary_held_predictions.csv.gz"]),compression="gzip")
def bal(y,e):
    loss=np.logaddexp(0,e)-y*e
    return .5*(loss[y==1].mean()+loss[y==0].mean())
res=held.groupby(["species","fold","model"]).apply(lambda x:bal(x.mapped_inside.values,x.eta.values),include_groups=False).rename("replay").reset_index()
t=scores[scores.setting=="n8_g6_p0.01"].merge(res,on=["species","fold","model"],validate="one_to_one")
assert len(t)==len(res)
replay=float(abs(t.loss-t.replay).max())
assert replay<1e-12
# Full replay of species-equal scores for every setting.
agg=scores.groupby(["setting","species","model"]).loss.mean().unstack()
aggerr=0.
for setting,g in agg.groupby(level=0):
    for m in g:
        aggerr=max(aggerr,abs(g[m].mean()-r["settings"][setting]["loss"][m]))
assert aggerr<1e-12
with Dataset(path) as n:
    get=lambda k:np.ma.filled(n[k][:],np.nan)
    names=n["species"][:].tolist();models=n["model"][:].tolist()
    H=get("horizontal_score");Q=get("conditional_height_allocation")
    common=get("common_support").astype(bool);pavd=get("PAVD");flag=get("vertical_extrapolation").astype(bool)
    X=get("trait_FL_PF_AR_D3_D5");lat=get("lat");lon=get("lon");x=get("x");y=get("y")
    sb=get("skeletal_between_fraction");ab=get("acoustic_between_fraction")
    assert H.shape==(6,17007,29) and Q.shape==(17007,29,7)
    assert common.sum()*7==2818011 and np.array_equal(np.isfinite(H),np.broadcast_to(common,H.shape))
    assert np.array_equal(np.isfinite(Q).all(2),common)
    closure=float(np.nanmax(abs(Q.sum(2)-1)));prod=0.;marg=0.;fderr=0.
    for i,m in enumerate(models):
        S=np.ma.filled(n["relative_suitability"][i],np.nan)
        assert np.array_equal(np.isfinite(S).all(2),common)
        prod=max(prod,float(np.nanmax(abs(S-H[i,:,:,None]*Q))))
        marg=max(marg,float(np.nanmax(abs(S.sum(2)-H[i]))))
        for k in np.linspace(0,len(lat)-1,71,dtype=int):
            a=common[k];hh=H[i,k,a].astype(float);hh/=hh.sum()
            q=Q[k,a].astype(float);q/=q.sum(1,keepdims=True)
            wt=(hh[:,None]*q).sum(0);W=hh[:,None]*q/wt[None,:]
            for T,obs in [(X[a,3:5],sb[i,k]),(X[a,1:2],ab[i,k])]:
                dist=((T[:,None,:]-T[None,:,:])**2).sum(2)
                g=hh@dist@hh
                alpha=sum(wt[j]*(W[:,j]@dist@W[:,j]) for j in range(7))
                fderr=max(fderr,abs(1-alpha/g-obs))
    assert max(closure,prod,marg,fderr)<1e-6
valid=common.any(0);sp=np.array(names)[valid].tolist()
def enc(a,dt="<f4"):return base64.b64encode(np.ascontiguousarray(a,dtype=dt).tobytes()).decode()
payload={"n":len(lat),"names":sp,"models":models,"x":enc(x/1000),"y":enc(y/1000),"lat":enc(lat),"lon":enc(lon),
    "H":enc(H[:,:,valid].transpose(0,2,1)),"Q":enc(Q[:,valid,:].transpose(1,2,0)),"P":enc(pavd.T),"F":enc(flag.T,"u1"),"SB":enc(sb),"AB":enc(ab)}
html="""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>MD-SDM2</title>
<style>*{box-sizing:border-box}body{background:#f6f8f7;color:#192f34;font:15px system-ui,sans-serif;margin:0;padding:16px}main{max-width:1200px;margin:auto}h1{font-size:24px}p{line-height:1.55}fieldset,.detail{border:1px solid #bdcbc5;background:white;padding:12px;border-radius:8px}label{display:inline-block;margin:6px 12px 6px 0}select,input{font:inherit;max-width:90vw}canvas{width:100%;border:1px solid #bdcbc5;border-radius:8px;background:white}.layout{display:grid;grid-template-columns:2fr 1fr;gap:12px;margin-top:12px}.b{display:grid;grid-template-columns:65px 1fr 65px;align-items:center;gap:5px;margin:7px 0}.bar{display:inline-block;background:#418b78;height:13px;border-radius:3px}small{color:#456}@media(max-width:760px){.layout{grid-template-columns:1fr}}</style>
<main><h1>MD-SDM2 | 構造応答型多次元SDM</h1><p>28種・17,007格子・地上0–35 m。水平モデルを切り替えて、高さ別の相対適性を比較できます。分布域ラベルによる相対スコアであり、真の占有確率ではありません。P_nativeは粗い分布域で学習したモデルの未検証の12 km投影です。鉛直配分は全モデルで固定。</p>
<fieldset><label>種 <select id="sp"></select></label><label>水平モデル <select id="model"><option value="0">従来</option><option value="1">気候2変数</option><option value="2">気候6変数</option><option value="3">気候＋森林量・高さ</option><option value="4" selected>詳細断面 P</option><option value="5">詳細断面 P_native（未検証）</option></select></label><label>表示 <select id="mode"><option value="S">高さ別相対適性 H×q</option><option value="H">水平 H</option><option value="Q">鉛直 q</option><option value="P">GEDI PAVD</option><option value="SB">骨格FD 層間割合</option><option value="AB">音響FD 層間割合</option></select></label><label>高さ <input id="height" type="range" min="0" max="6" value="2"><span id="ht"></span></label><label><input type="checkbox" id="stack">7高度帯を重ねる</label><label><input type="checkbox" id="mask">鉛直学習範囲外を除く</label></fieldset>
<div class="layout"><div><canvas id="map" width="900" height="610"></canvas><p id="legend"></p><small>色の上限は全モデル・全高度帯で共通（選択種・表示項目内）。立体表示の高さは強調した模式的投影です。</small></div><div class="detail"><b>選択格子</b><p id="info"></p><b>高さ配分・相対適性</b><div id="bars"></div><b>植生密度</b><div id="plants"></div></div></div></main>
<script>
const D=__PAYLOAD__,N=D.n,NS=D.names.length;
function arr(s,b=false){const a=Uint8Array.from(atob(s),c=>c.charCodeAt(0));return b?a:new Float32Array(a.buffer)}
const H=arr(D.H),Q=arr(D.Q),P=arr(D.P),F=arr(D.F,true),SB=arr(D.SB),AB=arr(D.AB),X=arr(D.x),Y=arr(D.y),LAT=arr(D.lat),LON=arr(D.lon);
const $=x=>document.getElementById(x),sp=$("sp"),model=$("model"),mode=$("mode"),h=$("height"),stack=$("stack"),mask=$("mask"),c=$("map"),ctx=c.getContext("2d");
D.names.forEach((s,i)=>{let o=document.createElement("option");o.value=i;o.textContent=s.replaceAll("_"," ");sp.append(o)});sp.value=Math.max(0,D.names.indexOf("carollia_perspicillata"));
let selected=0,pts=[],xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;for(let i=0;i<N;i++){xmin=Math.min(xmin,X[i]);xmax=Math.max(xmax,X[i]);ymin=Math.min(ymin,Y[i]);ymax=Math.max(ymax,Y[i])}
function val(m,s,b,i,k){let a=H[(m*NS+s)*N+i],q=Q[(s*7+b)*N+i];return k==="S"?a*q:k==="H"?a:k==="Q"?q:k==="P"?P[b*N+i]:k==="SB"?SB[m*N+i]:AB[m*N+i]}
function color(t){t=Math.max(0,Math.min(1,t));let a=[[40,58,108],[45,125,135],[113,181,113],[242,210,88]],i=Math.min(2,Math.floor(t*3)),v=t*3-i;return "rgb("+a[i].map((z,j)=>Math.round(z+v*(a[i+1][j]-z))).join(",")+")"}
let maxcache={};function vmax(s,k){let key=s+"|"+k;if(maxcache[key])return maxcache[key];let a=0;for(let m=0;m<6;m++)for(let b=0;b<7;b++)for(let i=0;i<N;i++){let v=val(m,s,b,i,k);if(Number.isFinite(v))a=Math.max(a,v)}return maxcache[key]=a||1}
function draw(){let s=+sp.value,m=+model.value,b=+h.value,k=mode.value,layer=["S","Q","P"].includes(k),three=stack.checked&&layer;h.disabled=!layer;stack.disabled=!layer;$("ht").textContent=5*b+"–"+(5*b+5)+" m";let max=vmax(s,k),bs=three?[0,1,2,3,4,5,6]:[b],scale=Math.min((three?720:820)/(xmax-xmin),(three?365:550)/(ymax-ymin)),dx=(900-(xmax-xmin)*scale)/2,dy=three?220:30;ctx.clearRect(0,0,900,610);pts=[];
for(let bb of bs){let lift=three?bb*28:0;for(let i=0;i<N;i++){let v=val(m,s,bb,i,k);if(!Number.isFinite(v)||mask.checked&&layer&&F[bb*N+i])continue;let px=dx+(X[i]-xmin)*scale,py=dy+(ymax-Y[i])*scale-lift;ctx.fillStyle=color(v/max);ctx.globalAlpha=three?.7:1;ctx.fillRect(px,py,three?2.7:3.4,three?2.7:3.4);if(bb===b||!three)pts.push([px,py,i])}if(three){ctx.globalAlpha=1;ctx.fillStyle="#345";ctx.fillText(5*bb+"–"+(5*bb+5)+"m",5,dy-lift+10)}}
ctx.globalAlpha=1;let p=pts.find(p=>p[2]===selected);if(p){ctx.strokeStyle="#d34";ctx.lineWidth=2;ctx.beginPath();ctx.arc(p[0],p[1],5,0,Math.PI*2);ctx.stroke()}$("legend").textContent="表示値：0 – "+max.toFixed(4)+"　（共通色範囲）";details()}
function details(){let s=+sp.value,m=+model.value,i=selected,H0=H[(m*NS+s)*N+i],q=[],p=[],a=[];for(let b=0;b<7;b++){q.push(Q[(s*7+b)*N+i]);p.push(P[b*N+i]);a.push(H0*q[b])}$("info").textContent=LAT[i].toFixed(3)+"°, "+LON[i].toFixed(3)+"° | H="+(Number.isFinite(H0)?H0.toFixed(4):"支持域外");function bars(id,vs,extra,max){let root=$(id);root.replaceChildren();vs.forEach((v,b)=>{let row=document.createElement("div");row.className="b";let t=document.createElement("small");t.textContent=5*b+"–"+(5*b+5)+"m";let span=document.createElement("span"),z=document.createElement("span");z.className="bar";z.style.width=(Number.isFinite(v)?Math.max(0,v/max*100):0)+"%";span.append(z);let n=document.createElement("small");n.textContent=Number.isFinite(v)?extra(v,b):"—";row.append(t,span,n);root.append(row)})}bars("bars",q,(v,b)=>(100*v).toFixed(1)+"% / "+a[b].toFixed(3),1);bars("plants",p,v=>v.toFixed(3),Math.max(...p,1e-9))}
c.addEventListener("click",e=>{let r=c.getBoundingClientRect(),px=(e.clientX-r.left)*900/r.width,py=(e.clientY-r.top)*610/r.height,best=Infinity;for(let p of pts){let d=(p[0]-px)**2+(p[1]-py)**2;if(d<best){best=d;selected=p[2]}}draw()});[sp,model,mode,h,stack,mask].forEach(x=>x.addEventListener("input",draw));draw();
</script></html>"""
v=o/"multidimensional_sdm_v2_viewer.html";v.write_text(html.replace("__PAYLOAD__",json.dumps(payload,separators=(",",":"))),encoding="utf8")
def dec(x):return np.frombuffer(base64.b64decode(x),dtype="<f4")
assert np.array_equal(dec(payload["H"]).reshape(6,len(sp),len(lat)),H[:,:,valid].transpose(0,2,1),equal_nan=True)
assert np.array_equal(dec(payload["Q"]).reshape(len(sp),7,len(lat)),Q[:,valid,:].transpose(1,2,0),equal_nan=True)
path.unlink()
r={"status":"VERIFIED_MD2_CUBE_AND_VIEWER","held_rows":len(held),"fold_checks":len(res),"fold_loss_error":replay,"aggregate_error":aggerr,"q_closure":closure,"S_product_error":prod,"H_closure":marg,"direct_Rao_max_error":fderr,"viewer_bytes":v.stat().st_size,"viewer_sha256":sh(v.read_bytes())}
(o/"readback.json").write_text(json.dumps(r,indent=2));print("MD2_READBACK "+json.dumps(r),flush=True)
