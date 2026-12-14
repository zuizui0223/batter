"""Read-only v13 versus v12 join-key audit; no fitting or scoring.

The frozen manifest is decoded as data only. Original model scripts are not
executed. Library header excerpts identify the current release; the Git commit
and byte-pinned contract/design supply the inspected scientific definitions.
"""
from pathlib import Path
import base64
import csv
import gzip
import hashlib
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SOURCE = HERE / 'source'
OUT = HERE / 'compact'
OUT.mkdir(exist_ok=True)
COMMIT = 'b11d968a64e06b8f2f1efdb7c628fc1c2c9f6d07'
V12_COMMIT = 'a0d38f6a9b8d0a60e51cd7c26a801b8e49f9acdf'
DESIGN_SHA = 'a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92'
CONTRACT_SHA = '1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read_csv(path, delimiter=','):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter=delimiter))

def write_csv(name, rows, columns):
    with (OUT/name).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        w.writerows(rows)

provenance = json.loads((SOURCE/'source_provenance.json').read_text())
assert provenance['commit'] == COMMIT
source_checks = []
for item in provenance['git_files']:
    path = SOURCE/item['name']
    data = path.read_bytes()
    blob = hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
    assert blob == item['sha'], item['name']
    source_checks.append({'name':item['name'], 'git_blob_sha1':blob,
                          'sha256':hashlib.sha256(data).hexdigest(), 'bytes':len(data)})

contract = json.loads((SOURCE/'CONTRACT.json').read_text())
assert sha(SOURCE/'CONTRACT.json') == CONTRACT_SHA
raw = gzip.decompress(base64.b64decode((SOURCE/'design_manifest.json.gz.b64').read_bytes()))
assert hashlib.sha256(raw).hexdigest() == DESIGN_SHA == contract['design_manifest_sha256']
manifest = json.loads(raw)
assert manifest['source_head_before_v13'] == V12_COMMIT
assert manifest['new_independent_holdout'] == 0
assert manifest['cohort_definition']['gedi'] is False
assert manifest['forest_fixed_predictor_in_any_v13_model'] is False
assert manifest['diet_definition']['source'] == 'archived functional trait source; no local resource measurement'
assert sha(SOURCE/'DESIGN_ja.md') == contract['design_document_sha256']
assert sha(SOURCE/'SOURCE_REVIEW_ja.md') == contract['source_review_sha256']

v12_taxon_path = ROOT/'v12_bridge/compact/v12_taxon_roster.csv'
v12_pair_path = ROOT/'v12_bridge/compact/v12_pair_join_keys.csv'
dsel_roster_path = ROOT/'v12_bridge/dsel_species_roster.tsv'
old_taxa = {x['taxon_key'] for x in read_csv(v12_taxon_path)}
old_pairs = {x['pair_id'] for x in read_csv(v12_pair_path)}
dsel = read_csv(dsel_roster_path, delimiter='\t')
new_taxa = set(manifest['numerical_universe']['taxon_keys'])
new_pairs = set(manifest['numerical_universe']['pair_ids'])
assert len(old_taxa) == len(new_taxa) == 24
assert old_taxa == new_taxa
assert len(old_pairs) == 91 and len(new_pairs) == 109
assert old_pairs.issubset(new_pairs)
assert manifest['policy_preservation']['new_taxon_keys'] == 0

parsed = []
for pair in sorted(new_pairs):
    landscape, method, condition, taxon = pair.split('|')
    assert taxon in new_taxa
    parsed.append({'pair_id':pair, 'landscape_id':landscape, 'method':method,
                   'condition':condition, 'taxon_key':taxon, 'added_vs_v12':pair not in old_pairs})
added = [x for x in parsed if x['added_vs_v12']]
counts = {}
for x in added:
    counts[x['landscape_id']] = counts.get(x['landscape_id'], 0) + 1
assert counts == {'Dzibilchaltun':3, 'Guacharacal':4, 'Guaribas_SEMA3':8, 'MorroSaoPedro':3}
assert len(added) == 18

roster = []
for taxon in sorted(new_taxa):
    rows = [x for x in parsed if x['taxon_key'] == taxon]
    roster.append({'taxon_key':taxon, 'present_in_v12':True, 'new_in_v13':False,
                   'v13_pair_count':len(rows), 'added_pair_count':sum(x['added_vs_v12'] for x in rows),
                   'v13_landscapes':';'.join(sorted({x['landscape_id'] for x in rows}))})
write_csv('v13_taxon_roster.csv', roster, list(roster[0]))
write_csv('v13_added_pair_keys.csv', added, list(added[0]))
join = []
for x in dsel:
    join.append({**x, 'v12_exact_match':x['taxon_key'] in old_taxa,
                 'v13_exact_match':x['taxon_key'] in new_taxa,
                 'direct_species_site_time_join_admitted':False})
assert len(join) == 5 and not any(x['v13_exact_match'] for x in join)
write_csv('dsel_v13_exact_species_join.csv', join, list(join[0]))
forest_rows = [{'landscape_id':key, 'added_pair_count':value} for key,value in counts.items()]
write_csv('v13_added_forest_counts.csv', forest_rows, list(forest_rows[0]))

receipt = {
    'status':'COMPLETE_READ_ONLY_DELTA_AUDIT',
    'source_repository':'zuizui0223/batter',
    'v13_final_readback_commit':COMMIT,
    'v12_final_readback_commit':V12_COMMIT,
    'library_sources':provenance['library_sources'],
    'library_read_scope':'Header excerpts identify release; full Library JSON and ZIP were not downloaded or independently byte-verified.',
    'git_source_checks':source_checks,
    'decoded_frozen_design_sha256':hashlib.sha256(raw).hexdigest(),
    'v13_original_data_file':manifest['data_file'],
    'v13_original_data_csv_sha256_from_frozen_manifest':manifest['output_pins'][manifest['data_file']],
    'v13_original_data_csv_downloaded':False,
    'v13_cohort_roster_sha256_from_frozen_manifest':manifest['cohort_roster_sha256'],
    'source_inventory_inputs':{str(p.relative_to(ROOT)):sha(p) for p in [v12_taxon_path,v12_pair_path,dsel_roster_path]},
    'v12_rows':91,
    'v13_rows':109,
    'added_rows':18,
    'removed_rows':0,
    'v12_taxa':24,
    'v13_taxa':24,
    'new_taxon_keys':sorted(new_taxa-old_taxa),
    'removed_taxon_keys':sorted(old_taxa-new_taxa),
    'added_forest_counts':counts,
    'v13_declared_cohort_counts':manifest['counts']['cohort'],
    'dsel_species_count':5,
    'dsel_v13_exact_taxon_intersection':sorted(new_taxa & {x['taxon_key'] for x in dsel}),
    'new_direct_join_ready':False,
    'diet_source_definition':manifest['diet_definition'],
    'response_definition':manifest['response'],
    'new_local_food_measurement_in_v13':False,
    'food_absence_claim_scope':'The v13 frozen model inputs/design; not an assertion that original publications lack every possible ancillary food observation.',
    'primary_rule_delta':'Remove unused GEDI availability gate; fixed source/taxonomy/diet/N>=5/panel support rules retained.',
    'new_independent_holdout':0,
    'v13_model_or_scoring_execution_by_this_audit':False,
    'large_zip_downloaded':False,
    'git_mutation_performed':False,
    'library_write_performed':False,
    'audit_code_sha256':sha(Path(__file__)),
    'output_sha256':{p.name:sha(p) for p in sorted(OUT.glob('*.csv'))},
}
(HERE/'v13_delta_receipt.json').write_text(json.dumps(receipt,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({k:receipt[k] for k in ['status','v13_final_readback_commit','v12_rows','v13_rows','added_forest_counts','new_taxon_keys','dsel_v13_exact_taxon_intersection','new_local_food_measurement_in_v13','new_direct_join_ready']},indent=2))
