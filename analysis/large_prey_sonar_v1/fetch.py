import pathlib,json,hashlib,subprocess,zipfile
for f,(url,h) in json.load(open('inputs.json')).items():
 if not pathlib.Path(f).exists():subprocess.run(['curl','--retry','2','-fsSL',url,'-o',f],check=True)
 if hashlib.sha256(open(f,'rb').read()).hexdigest()!=h:
  if f=='sd':print('Check the regenerated EIDC ZIP against its protocol and IM2 members')
  else:raise ValueError(f)
