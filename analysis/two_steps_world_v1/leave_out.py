"""python3 leave_out.py > results/leave_out.txt : the two main tests without each family and without each way of feeding"""
import os,io,contextlib,re; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); src=open('run.py').read(); ns={'__file__':os.path.join(HERE,'run.py')}; exec(src[:src.index("p1,m1,_=conv(")],ns); S,FD=ns['S'],ns['FD']
for nm,X in(('wing',ns['W']),('voice',ns['V'])):
    print(nm); k=X.dropna().index
    for lab,g in(('family',S.family),('food',FD)):
        for v in sorted(g[k].unique()):
            if (g[k]==v).sum()<3: continue
            s=io.StringIO()
            with contextlib.redirect_stdout(s): p=ns['conv'](X[g!=v],'x',1999,False)[0]
            m=re.search(r'difference ([+-][\d.]+)',s.getvalue()); print('  without %-18s difference %s P %.3f'%(v,m.group(1),p))
