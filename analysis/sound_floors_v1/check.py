"""python3 check.py > results/check.txt"""
import os,io,contextlib; os.chdir(os.path.dirname(os.path.abspath(__file__))); import numpy as np
src=open('run.py').read(); a,b=src.split("print('forests %d")[0],"q=f[f.type"+src.split("q=f[f.type",1)[1].split("for a,b in(('clutter','none')")[0]
def go(lab,cut):
    ns={'__file__':os.path.abspath('run.py')}; s=io.StringIO()
    exec(a.replace("sys.stdout",""),ns); ns['f']=cut(ns['f'],ns).reset_index(drop=True)
    with contextlib.redirect_stdout(s): exec(src[src.index("def st(ty)"):src.index("q=f[f.type")]+b,ns)
    print('%-52s %s'%(lab,s.getvalue().strip().replace('MAIN clutter sonar minus (none or open) inside forests: ','')))
go('all',lambda f,n:f); go('5+ captures',lambda f,n:f[f.n>=5]); go('10+ captures',lambda f,n:f[f.n>=10]); go('without leaf-nosed bats',lambda f,n:f[f.fam!='Phyllostomidae']); go('without fruit bats of the Old World',lambda f,n:f[f.fam!='Pteropodidae']); go('without Molossidae',lambda f,n:f[f.fam!='Molossidae']); go('without Vespertilionidae',lambda f,n:f[f.fam!='Vespertilionidae']); go('New World only',lambda f,n:f[f.world=='New']); go('Old World only',lambda f,n:f[f.world=='Old'])
