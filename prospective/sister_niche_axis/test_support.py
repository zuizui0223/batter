"""Small deterministic invariants; these are not ecological results."""
import io
from Bio import Phylo
import numpy as np
from sister_support import strict_cherries, overlap

def main():
    t=Phylo.read(io.StringIO("(((a:1,b:1):1,c:2):1,(d:1,e:1):2);"),"newick")
    names={s:s for s in "abcde"}
    assert sorted(strict_cherries(t,names,{"a","b","c","d","e"}))==[("a","b",1.0),("d","e",1.0)]
    # Removing b from the trait roster must not create an a-c sister pair.
    assert list(strict_cherries(t,names,{"a","c","d","e"}))==[("d","e",1.0)]
    a=np.array([True,True,False,False]); b=np.array([False,True,True,True])
    assert overlap(a,b)==(2,3,1,.5,.25)
    assert overlap(a,a)==(2,2,2,1.,1.)
    assert overlap(a,~a)==(2,2,0,0.,0.)
    try:
        overlap(a,np.zeros_like(a))
    except ValueError:
        pass
    else:
        raise AssertionError("zero range was admitted")
    print("Synthetic sister, missing-taxon and overlap invariants PASS")

if __name__=="__main__":
    main()
