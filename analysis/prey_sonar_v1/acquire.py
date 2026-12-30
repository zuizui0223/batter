"""Retrieve derivative stem density and original InsectChange tables."""
import json,subprocess,pathlib
for f,url in {**json.load(open('urls')),**json.load(open('turl'))}.items():
 if not (f.endswith('.csv') or f=='density.tif'):continue
 if not pathlib.Path(f).exists():subprocess.run(['curl','-fLsS','--retry','2',url,'-o',f],check=True)
subprocess.run(['sha256sum','-c','SOURCES'],check=True)
