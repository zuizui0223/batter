import requests,hashlib,json,pathlib
p=pathlib.Path("fd22_intake");p.mkdir(exist_ok=True);r=[]
sources={"appel.pdf":"https://ppbio.inpa.gov.br/sites/default/files/Appel_G_et_al_2022_Acta_Chiropterologica.pdf","macswiney.pdf":"https://www.uv.mx/personal/cmacswiney/files/2010/10/MacSwiney_etal_2008.pdf","wordley.pdf":"https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/ece3.3942"}
for n,u in sources.items():
 try:
  a=requests.get(u,timeout=(8,20));a.raise_for_status();b=a.content
  assert b.startswith(b"%PDF-") and len(b)<15*1024**2,"not PDF or size"
  (p/n).write_bytes(b);r.append(dict(name=n,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),status="retrieved",url=u))
 except Exception as e:r.append(dict(name=n,status="stop",error=str(e)[:300],url=u))
(p/"receipt.json").write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
