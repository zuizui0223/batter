import re,numpy as np,pandas as pd,zipfile,sys
names=pd.read_csv('names.csv').set_index('phylacine_name').accepted_key
assert names.index.is_unique
idx={k:i for i,k in enumerate(names.index)}
trans={};Cs=[];heights=[]
def parse():
 global pos
 if tokens[pos]=='(':
  pos+=1; ch=[parse()]
  while tokens[pos]==',':pos+=1;ch.append(parse())
  assert tokens[pos]==')';pos+=1
  if tokens[pos] not in [':',',',')',';']:pos+=1
  tips=[i for sub in ch for i in sub]
 else:
  k=trans[tokens[pos]];pos+=1
  tips=[idx[k]] if k in idx else []
 length=0.
 if tokens[pos]==':':pos+=1;length=float(tokens[pos]);pos+=1
 if len(tips)==1:C[tips[0],tips[0]]+=length
 elif tips and len(tips)<len(names):C[np.ix_(tips,tips)]+=length
 return tips
with zipfile.ZipFile(sys.argv[1]) as z:
 for line in z.open('Data/Phylogenies/Complete_phylogeny.nex'):
  l=line.decode().strip()
  m=re.fullmatch(r'(\d+)\s+([^,;]+)[,;]?',l)
  if m:trans[m[1]]=m[2].strip()
  if not l.upper().startswith('TREE '):continue
  tokens=re.findall(r'[^\s(),:;]+|[(),:;]',l[l.index('('):]);pos=0
  C=np.zeros((len(names),len(names)))
  assert len(set(parse()))==len(names)
  h=np.diag(C).mean();assert np.ptp(np.diag(C))<.002
  np.fill_diagonal(C,h);Cs.append(C);heights.append(h)
  if len(Cs)==20:break
print(len(Cs),heights,flush=True)
assert len(Cs)==20
np.savez_compressed('trees.npz',C=Cs,keys=names.to_numpy(str))
