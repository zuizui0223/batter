"""FD12 exact EltonTraits file recovery after Figshare metadata field-name error."""
import hashlib,json,pathlib,requests
p=pathlib.Path("fd12_elton");p.mkdir(exist_ok=True)
spec=[(5631084,"MamFuncDat.txt",579107,"59c3eee29d3ed0a33a002975a5a8cc75"),(5631090,"MamFuncDatSources.txt",31927,"0c67fa8bf6b6ccb7a38fc5229f84508b"),(5631093,"metadata.htm",51747,"03779ecd83873d08ff7def0249e93456")]
receipt=[]
for id,name,n,md in spec:
    r=requests.get("https://ndownloader.figshare.com/files/"+str(id),timeout=(10,30),headers={"Accept-Encoding":"identity"});r.raise_for_status()
    b=r.content
    assert len(b)==n and hashlib.md5(b).hexdigest()==md,name
    (p/name).write_bytes(b)
    receipt.append({"name":name,"id":id,"bytes":n,"md5":md,"sha256":hashlib.sha256(b).hexdigest()})
(p/"receipt.json").write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt,indent=2))
