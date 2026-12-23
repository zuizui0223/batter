"""Audit source matrices without filling unknown cells or treating periods as locations.
No production qualification is inferred from scheduled recording effort.
"""
import argparse, csv, hashlib, json
from collections import defaultdict, Counter
from decimal import Decimal
from pathlib import Path

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def read_csv(p, required):
    with open(p, encoding='utf-8-sig', newline='') as f:
        reader=csv.DictReader(f)
        if not set(required)<=set(reader.fieldnames or []):
            raise ValueError(f'{p}: missing columns {set(required)-set(reader.fieldnames or [])}')
        return [{k:(v or '').strip() for k,v in row.items() if k is not None} for row in reader]

def integer(x):
    d=Decimal(x)
    if not d.is_finite() or d<0 or d!=d.to_integral_value(): raise ValueError(f'bad count {x}')
    return int(d)

def number(x):
    d=Decimal(x)
    if not d.is_finite(): raise ValueError(f'bad number {x}')
    return d

def bdffp(p):
    rows=read_csv(p,['Season','Location','Transect','Distance','Habitat','Species','No.'])
    out=[]
    for r in rows:
        dist=number(r['Distance'])
        if abs(dist)>1000 or dist%50: raise ValueError('Unexpected distance; manually review')
        # Preserve native source IDs. Seasons are revisits, not distinct points.
        site=json.dumps([r['Location'],r['Transect'],format(dist.normalize(),'f')],separators=(',',':'))
        if r['Season'] not in {'Edge1','Edge2'} or r['Habitat'] not in {'U','C'}: raise ValueError('unknown season or stratum')
        out.append((site,r['Season'],r['Habitat'],r['Species'],integer(r['No.'])))
    return audit_counts(out,p,164)

def thayatal(p):
    # Explicit normalized export contract; no mapping from unknown archival formats.
    rows=read_csv(p,['site','period','layer','native_taxon','call_sequences'])
    out=[]
    for r in rows:
        if r['layer'] not in {'U','C'}: raise ValueError('layer must be mapped explicitly from source to U/C')
        out.append((r['site'],r['period'],r['layer'],r['native_taxon'],integer(r['call_sequences'])))
    return audit_counts(out,p,16)

def audit_counts(rows,path,expected_max):
    cells={}
    for s,t,z,taxon,n in rows:
        if not all((s,t,z,taxon)): raise ValueError('blank key')
        k=(s,t,z,taxon)
        if k in cells: raise ValueError(f'duplicate cell {k}; investigate rather than sum')
        cells[k]=n
    if not cells: raise ValueError('empty file')
    by_pair=defaultdict(set); by_visit=defaultdict(lambda:defaultdict(set)); by_site=defaultdict(set)
    for s,t,z,taxon in cells:
        by_pair[s,t,taxon].add(z); by_visit[s,t][z].add(taxon);by_site[s].add(t)
    if len(by_site)>expected_max: raise ValueError('more unique sites than published design; investigate identity')
    taxon_union=set(k[3] for k in cells)
    exact_pairs={k for k,v in by_pair.items() if v=={'U','C'}}
    matched_visits={k for k,v in by_visit.items() if set(v)=={'U','C'}}
    complete_visits={k for k,v in by_visit.items() if set(v)=={'U','C'} and v['U']==v['C']==taxon_union}
    complete_sites={s for s,ts in by_site.items() if all((s,t) in complete_visits for t in ts)}
    return {'original_sha256':sha(path),'source_rows':len(rows),'distinct_sites':len(by_site),
        'distinct_site_periods':len(by_visit),'native_taxa':sorted(taxon_union),
        'explicit_zero_cells':sum(n==0 for n in cells.values()),
        'matched_site_periods':len(matched_visits),'matched_taxon_site_periods':len(exact_pairs),
        'complete_matrix_site_periods':len(complete_visits),'complete_matrix_sites_all_observed_periods':len(complete_sites),
        'missing_cells_not_imputed':True,'verified_actual_effort':False,
        'formally_promoted_sites':0,'status':'counts audited only; verify sampling manifest, actual effort, taxonomy and prior DB lineage before promotion'}

def main():
    p=argparse.ArgumentParser();p.add_argument('--bdffp');p.add_argument('--thayatal');p.add_argument('--output',required=True)
    a=p.parse_args(); result={}
    if a.bdffp: result['BDFFP']=bdffp(a.bdffp)
    if a.thayatal: result['Thayatal']=thayatal(a.thayatal)
    if not result: p.error('provide at least one source file')
    Path(a.output).write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__': main()
