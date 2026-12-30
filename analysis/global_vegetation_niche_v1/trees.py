import re,subprocess,concurrent.futures,pathlib
def get(f):
 p=pathlib.Path("tiles")/f
 if not p.exists():subprocess.call(['curl','-fsL','--max-time','20','--retry','1','https://geodata.ucdavis.edu/geodata/landcover/30s/'+f,'-o',str(p)])
fs=re.findall('href="(WorldCover_trees_.*?tif)"',open('lc').read())
with concurrent.futures.ThreadPoolExecutor(10) as ex:list(ex.map(get,fs))
