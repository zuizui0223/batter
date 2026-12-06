"""Package byte-preserved FG5 data, code and audits; no ecological calculation."""
import hashlib
import json
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
AUDIT_ROOT = ROOT / "fg4_work" if (ROOT / "fg4_work").is_dir() else HERE / "audit_fg4"
members = {}

def add(name, path):
    assert name not in members, name
    members[name] = Path(path).read_bytes()

for name in ["FG5_BOUNDED_RESPONSE_PROTOCOL.md", "FG5_NUMERICAL_NOTE.md", "FG5_BOUNDED_RESPONSE_DECISION.md",
             "FG5_REPRODUCE.md", "fg5_bounded_response.py", "fg5_independent_solver.py", "fg4_expanded_guild_macro.py",
             "fg5_input_audit.zip", "fg5-bounded-response.yml", "create_fg5_deliverables.py", "package_fg5.py",
             "FG5_primary_comparison.csv", "FG5_all_contrasts.csv", "FG5_between_guild_comparison.csv", "FG5_species_primary.csv",
             "FG5_primary_gain.png", "FG5_primary_gain.svg", "ci_replay_verification.json", "execution_receipt.json"]:
    add(name, HERE / name)
for folder in ["fg5_results", "review", "ci_verified"]:
    for path in sorted((HERE / folder).iterdir()):
        if path.is_file():
            add(f"{folder}/{path.name}", path)
for name in ["fg4.zip", "b58f.zip", "fg5_verified.zip"]:
    add(f"inputs/{name}", HERE / "inputs" / name)
add("fg3_source_audit/candidate_native_areas.csv", HERE / "fg3_source_audit/candidate_native_areas.csv")
for name in ["fg4_verified.zip", "b58f.zip", "neobat.zip", "area_groups.json"]:
    add(f"audit_fg4/inputs/{name}", AUDIT_ROOT / "inputs" / name)
add("audit_fg4/fg3_source_audit/candidate_native_areas.csv", HERE / "fg3_source_audit/candidate_native_areas.csv")
for path in sorted((AUDIT_ROOT / "fg4_results").iterdir()):
    if path.is_file():
        add(f"audit_fg4/fg4_results/{path.name}", path)
manifest = {"format": "FG5 complete reproducibility bundle", "date_jst": "2026-12-06",
            "code_commit": "faed8ef2e92d1f13cbbf418c4937c56c184fe11c",
            "files": {name: {"bytes": len(b), "sha256": hashlib.sha256(b).hexdigest()} for name, b in sorted(members.items())}}
raw = (json.dumps(manifest, indent=2) + "\n").encode()
(HERE / "FG5_BUNDLE_MANIFEST.json").write_bytes(raw)
members["FG5_BUNDLE_MANIFEST.json"] = raw
target = HERE / "FG5_results_bundle.zip"
with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for name, b in sorted(members.items()):
        i = zipfile.ZipInfo(name, date_time=(2026, 12, 6, 0, 0, 0))
        i.compress_type = zipfile.ZIP_DEFLATED
        i.external_attr = 0o100644 << 16
        z.writestr(i, b, compresslevel=9)
with zipfile.ZipFile(target) as z:
    assert z.testzip() is None
    assert len(z.namelist()) == len(members)
    for name, b in members.items():
        assert z.read(name) == b, name
print(json.dumps({"file": str(target), "members": len(members), "bytes": target.stat().st_size, "sha256": hashlib.sha256(target.read_bytes()).hexdigest()}))
