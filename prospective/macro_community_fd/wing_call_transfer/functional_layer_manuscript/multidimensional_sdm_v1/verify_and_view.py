"""Independent readback and standalone browser explorer for fitted MD-SDM1."""
import sys,json,hashlib,zipfile,io,base64,ast
from pathlib import Path
import numpy as np
import pandas as pd
from netCDF4 import Dataset
P=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(exist_ok=True)
assert hashlib.sha256(P.read_bytes()).hexdigest()=="00bff88d72c8059ba55b59dacbf88b2a508163822a4f6856900e1a617bc1f516"
with zipfile.ZipFile(P) as z:
    assert z.testzip() is None
    names={Path(n).name:n for n in z.namelist() if not n.endswith("/")}
    assert len(names)==sum(not n.endswith("/") for n in z.namelist())
    for k in ["multidimensional_sdm.nc","result.json","held_predictions.csv"]:
        (O/k).write_bytes(z.read(names[k]))
r=json.loads((O/"result.json").read_text())
assert hashlib.sha256((O/"multidimensional_sdm.nc").read_bytes()).hexdigest()==r["netcdf_sha256"]
df=pd.read_csv(O/"held_predictions.csv")
ce=[];tv=[]
for a in df.itertuples():
    y=np.array(ast.literal_eval(a.observed));p=np.array(ast.literal_eval(a.predicted));cnt=np.array(ast.literal_eval(a.counts))
    assert len(y)==len(p)==len(cnt)==a.layers and np.max(abs(y-cnt/cnt.sum()))<1e-12
    assert abs(y.sum()-1)<1e-10 and abs(p.sum()-1)<1e-10 and (p>=0).all()
    ce.append(-np.sum(y[y>0]*np.log(np.maximum(p[y>0],1e-300))))
    tv.append(.5*abs(y-p).sum())
err_ce=float(np.max(abs(df.ce-ce)));err_tv=float(np.max(abs(df.tv-tv)))
df["ce_check"]=ce;df["tv_check"]=tv
err_agg=0.;checks=0
for (sc,split,cond),g in df.groupby(["scenario","split","conditional_effort"]):
    gg=g.groupby(["model","forest","condition"])[["ce_check","tv_check"]].mean().groupby(["model","forest"]).mean()
    for m,h in gg.groupby(level=0):
        a=r["held_scores"][f"{sc}|{split}|{cond}"][m]
        err_agg=max(err_agg,abs(h.ce_check.mean()-a["ce"]),abs(h.tv_check.mean()-a["tv"]))
        checks+=2
        for (_,f),v in h.iterrows():
            err_agg=max(err_agg,abs(v.ce_check-a["by_forest"][f]));checks+=1
assert max(err_ce,err_tv,err_agg)<1e-12
with Dataset(O/"multidimensional_sdm.nc") as nc:
    get=lambda k:np.ma.filled(nc[k][:],np.nan)
    species=nc["species"][:].tolist();models=nc["model"][:].tolist();j=models.index("J")
    H=get("horizontal_suitability");Q=get("conditional_height_allocation");S=get("relative_suitability")
    pavd=get("PAVD");lat=get("lat");lon=get("lon");x=get("x");y=get("y")
    flag=get("environment_extrapolation").astype(bool);trained=get("training_taxon").astype(bool)
    sb=get("skeletal_between_fraction");ab=get("acoustic_between_fraction")
    assert H.shape==(17007,29) and Q.shape==S.shape==(5,17007,29,7)
    assert np.array_equal(get("height_bounds_m"),np.column_stack([np.arange(7)*5,np.arange(1,8)*5]))
    valid=np.isfinite(H);assert int(valid.sum()*7)==r["mapped_species_height_values"]
    assert np.array_equal(np.isfinite(Q),np.broadcast_to(valid[None,:,:,None],Q.shape))
    assert np.array_equal(np.isfinite(S),np.isfinite(Q))
    qe=float(np.nanmax(abs(np.sum(Q,axis=-1)-1)))
    he=float(np.nanmax(abs(np.sum(S,axis=-1)-H[None,:,:])))
    pe=float(np.nanmax(abs(S-Q*H[None,:,:,None])))
    assert np.nanmin(Q)>=0 and np.nanmax(Q)<=1 and np.nanmin(S)>=0
    assert max(qe,he,pe)<5e-7
    assert np.sum(flag.any(1))==r["environment_outside_training_band_range_cells"]
    assert int(trained.sum())==r["n_training_taxa"]
    assert np.isfinite(pavd).all() and (pavd>=0).all()
    assert (sb>=-1e-6).all() and (sb<=1+1e-6).all() and (ab>=-1e-6).all() and (ab<=1+1e-6).all()
# Exact float32 payload for J only; model comparison remains in NetCDF. Species-major layout for rapid selection.
def enc(a,typ="<f4"):
    return base64.b64encode(np.ascontiguousarray(a,dtype=typ).tobytes()).decode()
supported=np.flatnonzero(valid.any(0));sp=[species[i] for i in supported]
payload={"n":len(lat),"names":sp,"trained":trained[supported].tolist(),"lon":enc(lon),"lat":enc(lat),"x":enc(x/1e3),"y":enc(y/1e3),
    "H":enc(H[:,supported].T),"Q":enc(Q[j][:,supported,:].transpose(1,2,0)),"S":enc(S[j][:,supported,:].transpose(1,2,0)),
    "PAVD":enc(pavd.T),"flag":enc(flag.T,"u1"),"skeletal":enc(sb[j]),"acoustic":enc(ab[j])}
html="""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>MD-SDM1 | 多次元SDM</title><style>
*{box-sizing:border-box}body{font:15px system-ui,sans-serif;color:#172f34;background:#f4f7f6;margin:0;padding:20px}main{max-width:1200px;margin:auto}h1{font-size:24px;margin:0 0 8px}p{line-height:1.5}fieldset{border:1px solid #bbc9c4;border-radius:8px;background:white;margin:12px 0;padding:10px}label{display:inline-block;margin:6px 14px 6px 0}select,button,input{font:inherit}select{max-width:90vw;padding:5px}canvas{width:100%;display:block;background:#fff;border:1px solid #b8c8c3;border-radius:8px;touch-action:manipulation}.layout{display:grid;grid-template-columns:2fr 1fr;gap:14px}.detail{border:1px solid #b8c8c3;background:white;border-radius:8px;padding:12px}small{color:#456} .bar{background:#dce9e6;height:12px;border-radius:3px;display:inline-block;vertical-align:middle}.pair{display:grid;grid-template-columns:58px 1fr 70px;gap:6px;align-items:center;margin:7px 0} @media(max-width:760px){.layout{grid-template-columns:1fr}}
</style><main><h1>MD-SDM1 — 高さ別の相対適性</h1><p>実際に推定した統合モデル J。17,007格子、28種、0–35 m / 7高度帯。水平スコアは既存の粗い分布域・気候モデルから引き継いだ条件付き予測です。検証済みの実際の占有確率や飛行高度ではありません。</p>
<fieldset><label>種 <select id="species"></select></label><label>表示 <select id="mode"><option value="S">高さ別相対適性 H×q</option><option value="Q">条件付き高さ配分 q</option><option value="PAVD">実測PAVD</option><option value="skeletal">骨格FD・層間割合</option><option value="acoustic">音響FD・層間割合</option></select></label><label>高さ帯 <input id="h" type="range" min="0" max="6" step="1" value="2"> <span id="ht"></span></label><label><input id="stack" type="checkbox"> 7層を立体表示</label><label><input id="supported" type="checkbox"> 環境範囲外を非表示</label></fieldset>
<div class="layout"><div><canvas id="map" width="900" height="600" aria-label="実データの高さ別分布地図"></canvas><p id="legend"></p><small>立体表示は高さを強調した模式的投影。格子を選ぶと右側にその場所の高さプロファイルが表示されます。</small></div><div class="detail"><h2 style="font-size:17px">選択した格子</h2><div id="info"></div><h3 style="font-size:15px">種の高さ配分 q</h3><div id="bars"></div><h3 style="font-size:15px">実測の植生密度 PAVD</h3><div id="plants"></div></div></div><p><small>モデルの学習に使った捕獲は6景観・22種。7種は形質・系統からの転移のみ（そのうち6種を地図化）。地図の環境範囲外フラグは学習景観の高さ帯別PAVDと樹冠高の範囲に基づく単純診断で、信頼区間ではありません。</small></p></main>
<script>
const D=__PAYLOAD__;
function arr(s,byte=false){const a=Uint8Array.from(atob(s),c=>c.charCodeAt(0));return byte?a:new Float32Array(a.buffer)}
const N=D.n,LON=arr(D.lon),LAT=arr(D.lat),X=arr(D.x),Y=arr(D.y),H=arr(D.H),Q=arr(D.Q),S=arr(D.S),P=arr(D.PAVD),F=arr(D.flag,true),SB=arr(D.skeletal),AB=arr(D.acoustic);
const $=s=>document.getElementById(s),sp=$("species"),mode=$("mode"),h=$("h"),stack=$("stack"),spt=$("supported");
D.names.forEach((n,i)=>{const o=document.createElement("option");o.value=i;o.textContent=n.replaceAll("_"," ")+(D.trained[i]?"":" [転移のみ]");sp.appendChild(o)});
sp.value=String(Math.max(0,D.names.indexOf("carollia_perspicillata")));
let selected=0,points=[],canvas=$("map"),ctx=canvas.getContext("2d"),xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;
for(let i=0;i<N;i++){xmin=Math.min(xmin,X[i]);xmax=Math.max(xmax,X[i]);ymin=Math.min(ymin,Y[i]);ymax=Math.max(ymax,Y[i])}
function val(s,b,i,m){let ix=(s*7+b)*N+i;return m==="S"?S[ix]:m==="Q"?Q[ix]:m==="PAVD"?P[b*N+i]:m==="skeletal"?SB[i]:AB[i]}
function color(v){v=Math.max(0,Math.min(1,v));let a=[[39,68,117],[44,126,127],[111,177,112],[239,204,86]],i=Math.min(2,Math.floor(v*3)),t=v*3-i;return "rgb("+a[i].map((z,j)=>Math.round(z+(a[i+1][j]-z)*t)).join(",")+")"}
function draw(){let s=+sp.value,b=+h.value,m=mode.value,isfd=m==="skeletal"||m==="acoustic",three=stack.checked&&!isfd;h.disabled=isfd;stack.disabled=isfd;$("ht").textContent=(5*b)+"–"+(5*b+5)+" m";let bs=three?[0,1,2,3,4,5,6]:[b],max=0;
for(let bb of bs)for(let i=0;i<N;i++){let v=val(s,bb,i,m);if(Number.isFinite(v)&&(!spt.checked||!F[bb*N+i]))max=Math.max(max,v)}
if(max<=0)max=1;ctx.clearRect(0,0,900,600);points=[];const scale=Math.min((three?720:800)/(xmax-xmin),(three?360:530)/(ymax-ymin)),dx=(900-(xmax-xmin)*scale)/2,dy=three?230:30;
for(let bb of bs){let lift=three?bb*29:0;for(let i=0;i<N;i++){let v=val(s,bb,i,m);if(!Number.isFinite(v)||spt.checked&&F[bb*N+i])continue;let px=dx+(X[i]-xmin)*scale,py=dy+(ymax-Y[i])*scale-lift;
ctx.fillStyle=color(v/max);ctx.globalAlpha=three?.67:1;ctx.fillRect(px,py,three?2.5:3.3,three?2.5:3.3);if(bb===b||!three)points.push([px,py,i]);}
if(three){ctx.globalAlpha=1;ctx.fillStyle="#334";ctx.font="12px system-ui";ctx.fillText((5*bb)+"–"+(5*bb+5)+"m",8,dy-lift+12)}}
ctx.globalAlpha=1;let found=points.find(a=>a[2]===selected);if(found){ctx.strokeStyle="#e44";ctx.lineWidth=2;ctx.beginPath();ctx.arc(found[0],found[1],6,0,Math.PI*2);ctx.stroke()}
$("legend").textContent=(m==="S"?"相対適性":m==="Q"?"配分":m==="PAVD"?"PAVD (m²/m³)":"層間FD割合")+"  0 – "+max.toFixed(4)+"（表示範囲内の最大値で色を規格化）";details()}
function details(){let s=+sp.value,i=selected,q=[],p=[];for(let b=0;b<7;b++){q.push(Q[(s*7+b)*N+i]);p.push(P[b*N+i])}
$("info").textContent="緯度 "+LAT[i].toFixed(3)+"°, 経度 "+LON[i].toFixed(3)+"°｜水平相対適性 "+(Number.isFinite(H[s*N+i])?H[s*N+i].toFixed(4):"支持域外")+"｜環境範囲外 "+Array.from({length:7},(_,b)=>F[b*N+i]).reduce((a,b)=>a+b,0)+"/7帯";
function bar(target,vs,percent){let max=percent?1:Math.max(...vs,1e-9);$(target).replaceChildren();vs.forEach((v,b)=>{let e=document.createElement("div");e.className="pair";let t=document.createElement("small");t.textContent=(b*5)+"–"+(b*5+5)+"m";let w=document.createElement("span");let x=document.createElement("span");x.className="bar";x.style.background=percent?"#3d8c7b":"#7b9a59";x.style.width=(Number.isFinite(v)?Math.max(0,v/max*100):0)+"%";w.append(x);let n=document.createElement("small");n.textContent=Number.isFinite(v)?(percent?(100*v).toFixed(1)+"%":v.toFixed(3)):"—";e.append(t,w,n);$(target).appendChild(e)})}bar("bars",q,true);bar("plants",p,false)}
canvas.addEventListener("click",e=>{let r=canvas.getBoundingClientRect(),px=(e.clientX-r.left)*900/r.width,py=(e.clientY-r.top)*600/r.height,dist=Infinity;for(let p of points){let d=(p[0]-px)**2+(p[1]-py)**2;if(d<dist){dist=d;selected=p[2]}}draw()});[sp,mode,h,stack,spt].forEach(e=>e.addEventListener("input",draw));draw();
</script></html>"""
(O/"multidimensional_sdm_viewer.html").write_text(html.replace("__PAYLOAD__",json.dumps(payload,separators=(",",":"))),encoding="utf-8")
# Verify encoded layout against original cube at sampled species/cells/bands.
def dec(s,typ="<f4"):return np.frombuffer(base64.b64decode(s),dtype=typ)
q=dec(payload["Q"]).reshape(len(sp),7,len(lat));s=dec(payload["S"]).reshape(len(sp),7,len(lat))
assert np.array_equal(q,Q[j][:,supported,:].transpose(1,2,0),equal_nan=True)
assert np.array_equal(s,S[j][:,supported,:].transpose(1,2,0),equal_nan=True)
summary={"status":"VERIFIED_CUBE_AND_OFFLINE_VIEWER","held_prediction_rows":len(df),"held_score_checks":checks,"ce_error":err_ce,"tv_error":err_tv,"aggregate_error":err_agg,"q_closure":qe,"H_closure":he,"product_error":pe,"species":len(sp),"viewer_bytes":(O/"multidimensional_sdm_viewer.html").stat().st_size,"viewer_sha256":hashlib.sha256((O/"multidimensional_sdm_viewer.html").read_bytes()).hexdigest(),"netcdf_sha256":r["netcdf_sha256"]}
(O/"readback.json").write_text(json.dumps(summary,indent=2))
# Do not reupload unchanged cube twice; original artifact remains canonical.
for k in ["multidimensional_sdm.nc","result.json","held_predictions.csv"]:(O/k).unlink()
print("MD_SDM_READBACK "+json.dumps(summary),flush=True)
