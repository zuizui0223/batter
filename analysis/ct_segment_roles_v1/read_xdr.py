"""Strict reader for the two observed RDX3 numeric array objects; no R runtime needed."""
import gzip, struct
import numpy as np
from pathlib import Path
def read_array(p):
    b=gzip.decompress(Path(p).read_bytes())
    assert b[:7]==b'RDX3\nX\n'
    off=7
    def readi():
        nonlocal off
        z=struct.unpack_from('>i',b,off)[0];off+=4;return z
    def chars():
        nonlocal off
        ll=readi()
        if ll==-1:return None
        assert 0<=ll<100000
        out=b[off:off+ll].decode('utf-8');off+=ll
        return out
    def char_obj():
        flag=readi()
        assert flag&255==9,flag
        return chars()
    assert readi()==3;readi();readi()
    assert chars()=='UTF-8'
    assert readi()==1026 and readi()==1
    name=char_obj()
    assert readi()==526
    n=readi()
    values=np.frombuffer(b,dtype='>f8',count=n,offset=off).astype(float);off+=8*n
    assert readi()==1026 and readi()==1 and char_obj()=='dim'
    assert readi()==13 and readi()==3
    shape=tuple(readi() for _ in range(3));assert np.prod(shape)==n
    assert readi()==1026 and readi()==1 and char_obj()=='dimnames'
    assert readi()==19 and readi()==3
    names=[]
    for k in shape:
        f=readi()
        if f==254:names.append(None);continue
        assert f==16 and readi()==k,(f,k)
        names.append([char_obj() for _ in range(k)])
    assert all(x is None or len(x)==k for x,k in zip(names,shape))
    # R terminates attribute pairlist and workspace binding list with NILVALUE.
    assert b[off:] == b'\x00\x00\x00\xfe'*2, b[off:].hex()
    return name,values.reshape(shape,order='F'),names
if __name__=='__main__':
    for f in Path(__file__).parent.joinpath('inputs').glob('*.RData'):
        nm,a,ds=read_array(f)
        print(nm,a.shape,ds[0],ds[1],ds[2][:5])
        print(a[:,:,0])
