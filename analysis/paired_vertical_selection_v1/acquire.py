"""Download only author-released inputs. No API credentials or protected downloads."""
from pathlib import Path
import hashlib,sys
from urllib.request import urlopen,Request
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('artifacts/paired_vertical_v1')
out.mkdir(parents=True,exist_ok=True)
base='https://raw.githubusercontent.com/jvigues/mammals-forest-layers/9d67e0d3ae222af51c9d7d3a90a12749033c757b/'
files={
'mammal_actv_sel.csv':(base+'data/mammal_actv_sel.csv','79e161de69bb1312c60bbdd83bddca8be1f99ccbee755d616a53ac68535250ed'),
'2.1_bat_layer_activity.R':(base+'code/2.1_bat_layer_activity.R','985e5799adbf3bbb57e2c4266fda4e753f6594e3b934dfcdd50634b8968d846f'),
'2.2_GAMs.R':(base+'code/2.2_GAMs.R','12278671b35df40c1b05f007a049b83962196453962781003c9248549af88ee8'),
'lagern_pdf':('https://www.dora.lib4ri.ch/wsl/dload/wsl:45123/PDF/view','b0055eb26caafa9b7437db9816c98ea36ac3dacbfce0be2778ef849e70169ee4')}
for name,(url,expected) in files.items():
 p=out/name
 b=p.read_bytes() if p.exists() else urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=60).read()
 got=hashlib.sha256(b).hexdigest()
 if got!=expected:raise RuntimeError(f'{name}: SHA256 mismatch {got}')
 if not p.exists():p.write_bytes(b)
 print(name,len(b),got)
