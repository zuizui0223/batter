import hashlib,io,json,csv,os
from pathlib import Path
from urllib.parse import quote
import requests
out=Path("splot_public_mirror");out.mkdir(exist_ok=True)
tmp=Path("splot_raw");tmp.mkdir(exist_ok=True)
ref="1bfcad669ae1a7e6f0a419159dd3051e83bdd26b"
base="https://media.githubusercontent.com/media/ezequielscott/sPlotOpen/"+ref+"/3474_76_Dataset/"
files=[("header","sPlotOpen_header(3).txt",24975505,"b20e21c70bf1c7fc2d79db403797e018bacbc38f74bb851dcf28825bc131977a"),("DT","sPlotOpen_DT(2).txt",149887161,"34769ec86f937dd80107efb00419b84b0184a4214dfebf168777e9c3b632f0de"),("description","sPlotOpen_Metadata_dataset_3474(5).txt",11542,"2b7d1462bfc9af2958f1d4f81267bc406ea1d3d0f6ef696c51f76ae52af313f2")]
report={"source_ref":ref,"manifest_version":5806,"files":{}}
def fetch(tag,name,size,h):
    p=tmp/(tag+".txt");u=base+quote(name)
    d={"url":u,"expected_bytes":size,"expected_sha256":h};report["files"][tag]=d
    try:
        with requests.get(u,timeout=(15,45),stream=True,headers={"User-Agent":"Public research source audit"}) as r:
            d.update(http=r.status_code,type=r.headers.get("Content-Type"))
            r.raise_for_status();sha=hashlib.sha256();n=0
            with p.open("wb") as f:
                for b in r.iter_content(262144):
                    sha.update(b);n+=len(b)
                    if n>size:raise ValueError("source size exceeded")
                    f.write(b)
            d.update(bytes=n,sha256=sha.hexdigest())
            assert n==size and sha.hexdigest()==h
        d["status"]="VERIFIED"
        return p
    except Exception as e:
        d.update(status="STOP",error=repr(e)[:400]);return None
# Header first; do not spend bandwidth on full DT unless schema supports location.
try:
    H=fetch(*files[0]);description=fetch(*files[2])
    if description is not None:(out/"description.txt").write_bytes(description.read_bytes())
    if H is None:raise ValueError("header access stop")
    with H.open(encoding="utf-8-sig",newline="") as f:
        reader=csv.DictReader(f,delimiter="\t");cols=reader.fieldnames;report["header_columns"]=cols
        key="PlotObservationID";assert key in cols
        candlat=[c for c in cols if c.lower() in ("latitude","lat","decimallatitude")]
        candlon=[c for c in cols if c.lower() in ("longitude","lon","long","decimallongitude")]
        assert len(candlat)==len(candlon)==1,(candlat,candlon)
        selected=set();keys=set();n=0;invalid=0
        with (out/"header_window.tsv").open("w",newline="",encoding="utf-8") as dest:
            wr=csv.DictWriter(dest,fieldnames=cols,delimiter="\t");wr.writeheader()
            for row in reader:
                n+=1;assert row[key] not in keys and row[key];keys.add(row[key])
                try:x=float(row[candlon[0]]);y=float(row[candlat[0]])
                except (TypeError,ValueError):invalid+=1;continue
                if -90<=x<=-30 and -60<=y<=15:wr.writerow(row);selected.add(row[key])
    report.update(header_rows=n,invalid_coords=invalid,window_plots=len(selected))
    if not selected:raise ValueError("empty window")
    S=fetch(*files[1])
    if S is None:raise ValueError("species data access stop")
    seen=set();unknown=0;nr=0;ns=0;invalid_utf8_rows=0;invalid_utf8_window_rows=0
    with S.open(encoding="utf-8-sig",errors="surrogateescape",newline="") as f,(out/"DT_window.tsv").open("w",newline="",encoding="utf-8",errors="surrogateescape") as dest:
        reader=csv.DictReader(f,delimiter="\t");cols=reader.fieldnames;report["DT_columns"]=cols;assert key in cols
        wr=csv.DictWriter(dest,fieldnames=cols,delimiter="\t");wr.writeheader()
        for row in reader:
            nr+=1;pid=row[key]
            invalid=any(0xDC80<=ord(ch)<=0xDCFF for value in row.values() if isinstance(value,str) for ch in value)
            invalid_utf8_rows+=int(invalid)
            invalid_utf8_window_rows+=int(invalid and pid in selected)
            if pid not in keys:unknown+=1
            if pid in selected:wr.writerow(row);seen.add(pid);ns+=1
    report.update(status="WINDOW_RECOVERED",DT_rows=nr,DT_window_rows=ns,window_plots_with_DT=len(seen),DT_keys_not_in_header=unknown,invalid_utf8_rows=invalid_utf8_rows,invalid_utf8_window_rows=invalid_utf8_window_rows)
    for p in (out/"header_window.tsv",out/"DT_window.tsv"):report[p.name+"_sha256"]=hashlib.sha256(p.read_bytes()).hexdigest()
except Exception as e:report.update(status="SOURCE_OR_SCHEMA_STOP",error=repr(e)[:400])
(out/"receipt.json").write_text(json.dumps(report,indent=2))
print(json.dumps(report))
