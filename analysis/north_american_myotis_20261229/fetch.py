"""Download publicly accessible PDFs (no login), verify frozen byte hashes, regenerate text."""
from pathlib import Path
from urllib.request import urlopen, Request
import hashlib, subprocess
P=Path(__file__).parent; I=P/'inputs'; I.mkdir(exist_ok=True)
sources={
'miller_allen_1928':('https://zenodo.org/records/14817822/files/Miller%20and%20Allen%20-%201928%20-%20The%20American%20bats%20of%20the%20genera%20Myotis%20and%20Pizonyx.pdf?download=1','a4f7b7bf207eec46554deed35ee27abb1d04ed8fd9e31ee274ad8531f16ccd05'),
'indiana_lee_2004':('https://zoolstud.sinica.edu.tw/JournalsO/43/43-03-07.pdf','3dda8dc336d460b008ae2e9ea7059b6d4bd705934424edd9e128e403a1b99933'),
'illinois_1989':('https://www.eaglehill.us/programs/journals/nabr/BRN-archives/Volume30.pdf','c8490faff7126792eee0c9de7e821574545723537a68a8fed2e95acfe4e51acc'),
'humboldt_2018':('https://files.ceqanet.lci.ca.gov/213230-2/attachment/H-r3B94lJAGXldX_jW5-e_N2mMncd46dBZu_JQUBaqV19kBmMucIFw0oJGdoLiJoWg8fGXCfAahbWQFC0','372ec084056314d184a7abd31663eb5bb289128dd6998059cdb1ea031fe226bb')
}
for stem,(url,sha) in sources.items():
 path=I/(stem+'.pdf')
 if not path.exists():
  with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=180) as f, path.open('wb') as o:
   while data:=f.read(1024*1024):o.write(data)
 assert hashlib.sha256(path.read_bytes()).hexdigest()==sha, f'Changed source: {path}'
 subprocess.run(['pdftotext','-layout',str(path),str(I/(stem+'.txt'))],check=True)
 print('Verified:',stem)
