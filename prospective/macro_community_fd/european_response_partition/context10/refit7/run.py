"""Full refit after removing the two prior focal taxa and single-provider N. leisleri."""
import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'refit8'))
from refit import run
from check import check


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    excluded = ('5218507','2432439','5218522')
    names = ['Plecotus auritus','Myotis daubentonii','Nyctalus leisleri']
    run(HERE, args.workers, excluded, names)
    check(HERE, excluded)
