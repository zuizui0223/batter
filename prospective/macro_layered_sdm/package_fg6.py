"""Package completed FG6 evidence and exact source inputs, without fitting."""
from pathlib import Path
import hashlib
import json
import zipfile

ROOT = Path(__file__).resolve().parent
WORKSPACE = ROOT.parent
files = {}

def add(source, member):
    source = Path(source)
    if not source.is_file():
        raise FileNotFoundError(source)
    if member in files:
        raise ValueError('duplicate archive name: ' + member)
    files[member] = source.read_bytes()

names = [
    'FG6_RESOURCE_EXTENSION_PROTOCOL.md', 'FG6_INPUT_RULE_REASSESSMENT.md',
    'FG6_REPRODUCE.md', 'FG6_EXECUTION_RECEIPT.json', 'FG6_STATE.json',
    'FG6_CI_REPRODUCIBILITY.json', 'protocol_freeze_receipt.json',
    'plant_source_reassessment_receipt.json', 'frozen_inputs_receipt.json',
    'fg6_prepare_inputs.py', 'fg6_resource_extension.py', 'fg6_make_deliverables.py',
    'fg3_resource_guild_support.py', 'fg4_expanded_guild_macro.py',
    'fg5_bounded_response.py', 'fg5_independent_solver.py',
    'fg6_frozen_inputs.zip', 'fg6-resource-extension.yml', 'package_fg6.py',
]
for name in names:
    add(ROOT / name, 'fg6_work/' + name)
for folder in ['deliverables', 'fg6_results', 'frozen_inputs', 'food_audit', 'roster_audit',
               'design_audit', 'input_independent_review', 'scorer_static_review',
               'score_review', 'numerical_review']:
    for p in sorted((ROOT / folder).rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts and p.suffix != '.pyc':
            add(p, 'fg6_work/' + str(p.relative_to(ROOT)))
for name in ['b54.zip', 'b58f.zip', 'fg1.zip', 'neobat.zip', 'fg4.zip', 'fg5.zip',
             'later.zip', 'area_groups.json', 'fg6_verified.zip']:
    add(ROOT / 'inputs' / name, 'fg6_work/inputs/' + name)
for name in ['candidate_native_areas.csv', 'candidate_exact_names.csv']:
    add(ROOT / 'fg3_source_audit' / name, 'fg6_work/fg3_source_audit/' + name)

# Preserve the exact paths used by the completed independent source-input
# audit. These are duplicate immutable data bytes, not regenerated inputs.
legacy = {
    'fg4_work/inputs/b58f.zip': ROOT / 'inputs/b58f.zip',
    'fg4_work/inputs/neobat.zip': ROOT / 'inputs/neobat.zip',
    'fg4_work/inputs/fg4_verified.zip': ROOT / 'inputs/fg4.zip',
    'fg4_work/inputs/area_groups.json': ROOT / 'inputs/area_groups.json',
    'fg4_work/FG4_later_intake.zip': ROOT / 'inputs/later.zip',
    'fg3_work/source_audit/candidate_native_areas.csv': ROOT / 'fg3_source_audit/candidate_native_areas.csv',
    'fg5_work/inputs/fg5_verified.zip': ROOT / 'inputs/fg5.zip',
}
for member, source in legacy.items():
    add(source, member)

manifest = {
    'stage': 'FG6', 'complete': True,
    'protocol_commit': 'e1ffed29c0fbe21ce1c5d96bb1d7e156a9894dd9',
    'executed_code_commit': '02b065f3d423ca3620bb484e2acc0bdd521aae73',
    'ci_run_id': 47653853108,
    'files': {name: {'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest()}
              for name, data in sorted(files.items())},
}
raw_manifest = (json.dumps(manifest, indent=2) + '\n').encode()
(ROOT / 'FG6_BUNDLE_MANIFEST.json').write_bytes(raw_manifest)
files['FG6_BUNDLE_MANIFEST.json'] = raw_manifest
files['README.md'] = b'# Completed FG6 analysis\n\nStart at fg6_work/deliverables/FG6_RESULT_JA.md.\nReproduction: fg6_work/FG6_REPRODUCE.md.\nAll file hashes are in FG6_BUNDLE_MANIFEST.json.\n'
out = ROOT / 'FG6_results_bundle.zip'
with zipfile.ZipFile(out, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for name, data in sorted(files.items()):
        info = zipfile.ZipInfo(name, date_time=(2026,12,6,0,0,0))
        info.compress_type = zipfile.ZIP_DEFLATED
        info.external_attr = 0o100644 << 16
        z.writestr(info, data, compresslevel=9)
with zipfile.ZipFile(out) as z:
    assert z.testzip() is None
    assert len(z.namelist()) == len(files)
    for name, item in manifest['files'].items():
        assert hashlib.sha256(z.read(name)).hexdigest() == item['sha256'], name
receipt = {'file': out.name, 'bytes': out.stat().st_size,
           'sha256': hashlib.sha256(out.read_bytes()).hexdigest(),
           'members': len(files), 'hashed_members': len(manifest['files']),
           'crc_and_member_hashes_verified': True}
(ROOT / 'FG6_BUNDLE_RECEIPT.json').write_text(json.dumps(receipt, indent=2) + '\n')
print(json.dumps(receipt))
