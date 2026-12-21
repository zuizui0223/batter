"""Strict parser for this pinned XDR v3 R array, not a generic R serialization reader."""
import gzip,struct,pathlib
import numpy as np
def read(path):
 b=gzip.decompress(pathlib.Path(path).read_bytes());assert b.startswith(b'RDX3\nX\n')
 pos=7
 def i():
  nonlocal pos
  v=struct.unpack_from('>i',b,pos)[0];pos+=4;return v
 def take(n):
  nonlocal pos
  v=b[pos:pos+n];pos+=n;return v
 def char():
  assert i() in (9,0x40009);n=i();return None if n==-1 else take(n).decode('utf-8')
 def tag(s):
  assert i()==0x402 and i()==1 and char()==s
 def chars():
  assert i()==16;n=i();return [char() for _ in range(n)]
 assert i()==3;i();i();assert take(i())==b'UTF-8'
 tag('handwing.array');assert i()==0x20e;n=i();assert n==3996
 a=np.frombuffer(take(n*8),dtype='>f8')
 tag('dim');assert i()==13 and i()==3;dim=tuple(i() for _ in range(3));assert dim==(18,2,111)
 tag('dimnames');assert i()==19 and i()==3
 landmarks,axes,species=chars(),chars(),chars()
 assert len(landmarks)==18 and len(axes)==2 and len(species)==111 and len(set(species))==111
 assert i()==254 and i()==254 and pos==len(b)
 a=a.reshape(dim,order='F');return a,landmarks,axes,species
if __name__=='__main__':
 import sys
 a,l,x,s=read(sys.argv[1]);print(l,x,s)
