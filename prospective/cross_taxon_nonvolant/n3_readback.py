import json, pathlib, itertools, collections, math
import numpy as np, openpyxl
d=json.loads(pathlib.Path('n3_results.json').read_text())
w=openpyxl.load_workbook('intake/4643701/Mottl_mosaic_2020_Oikos.xlsx',read_only=True,data_only=True)
taxonomy={str(r[0]).strip():str(r[4]).strip().split()[0] for r in w['AntSpeciesTable'].iter_rows(min_row=2,values_only=True) if r[0] and r[4]}
prefix_to_genus=collections.defaultdict(set);genus_to_prefix=collections.defaultdict(set)
for s,g in taxonomy.items():
    prefix_to_genus[s.split()[0]].add(g);genus_to_prefix[g].add(s.split()[0])
print('TAXONOMY',json.dumps({'prefix_conflicts':{x:sorted(y) for x,y in prefix_to_genus.items() if len(y)>1},'genus_conflicts':{x:sorted(y) for x,y in genus_to_prefix.items() if len(y)>1},'mapping_size':len(taxonomy)}),flush=True)
out={}
for key in ('primary','canopy','full','100m'):
    q=d[key];rows=q['centers'];b=collections.defaultdict(dict)
    for r in rows:b[r['block']][r['species']]=r
    rec=[];used=set();checks=0
    for x,z in itertools.combinations(sorted(b),2):
        ss=sorted(b[x].keys() & b[z].keys())
        pp=list(itertools.combinations(ss,2))
        if not pp:continue
        wgt=1/(len(pp)*q['contexts'])
        local=[]
        for s,t in pp:
            a=b[x][s]['center']-b[x][t]['center'];c=b[z][s]['center']-b[z][t]['center']
            score=.5 if abs(a*c)<1e-10 else float(a*c>0)
            gap=(abs(a)-abs(c))**2
            rec.append((taxonomy[s]==taxonomy[t],score,gap,wgt))
            local.append((score,gap));used.update((x,s),(x,t),(z,s),(z,t)) if False else used.update([(x,s),(x,t),(z,s),(z,t)])
        ledger=next(v for v in q['ledger'] if v['a']==x and v['b']==z)
        assert abs(np.mean([a for a,g in local])-ledger['rank'])<1e-12
        assert abs(np.mean([g for a,g in local])-ledger['gap'])<1e-12;checks+=2
    assert abs(sum(r[1]*r[3] for r in rec)-q['rank']['obs'])<1e-12
    assert abs(sum(r[2]*r[3] for r in rec)-q['gap_m2'])<1e-12;checks+=2
    groups={}
    for same in (True,False):
        rr=[r for r in rec if r[0]==same];sw=sum(r[3] for r in rr)
        groups['same_genus' if same else 'different_genus']={'comparisons':len(rr),'weight':sw,'rank':sum(r[1]*r[3] for r in rr)/sw if sw else None,'mean_squared_gap_change':sum(r[2]*r[3] for r in rr)/sw if sw else None}
    bad={}
    if key in ('primary','canopy'):
        for a,s in used:
            r=b[a][s];why=[]
            if r['trees']<2:why.append('single_tree')
            if r['var'] is None:why.append('missing_variance')
            elif r['var']<=1e-10:why.append('zero_variance')
            if r['boot_missing'] is None or r['boot_missing']>.1:why.append('missing_bootstrap_support')
            if why:bad[a+'|'+s]=why
    out[key]={'checks':checks,'groups':groups,'used_cells':len(used),'variance_gate_failures':bad,'leave_block':q['leave_block']}
    print('AUDIT_RESULT',key,json.dumps(out[key]),flush=True)
pathlib.Path('n3_readback.json').write_text(json.dumps(out,indent=2))
