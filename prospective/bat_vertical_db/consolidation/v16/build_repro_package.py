#!/usr/bin/env python3
"""Package verified v16 diagnostics and the exact immutable v15 common archive.

This script performs no model fitting, scientific recalculation, or uploading.
It refuses incomplete or altered receipts and an existing output directory.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import stat
import zipfile


HERE = Path(__file__).resolve().parent
ARCHIVE_ROOT = "BatVerticalDB_v16_transfer_diagnostics"
ARCHIVE_NAME = ARCHIVE_ROOT + "_20261215.zip"
SOURCE_NAME = "BatVerticalDB_v15_trait_blocks_20261215_common.zip"
SOURCE_ROOT = "BatVerticalDB_v15_trait_blocks"
SOURCE_SHA = "9dd17b551a1a31427e718d7b01c4a1f6a190cf9388e90a08361c64febfdacbde"
SOURCE_BYTES = 5446791
BLOCK = 1024 * 1024
IGNORED_PARTS = {"__pycache__", ".git", ".pytest_cache", ".venv", "node_modules", "logs"}
TEXT_SUFFIXES = {".py", ".json", ".csv", ".md", ".txt", ".yaml", ".yml", ".tsv", ".sha256", ".svg"}
PAYLOAD_SUFFIXES = TEXT_SUFFIXES | {".png", ".pdf"}
FIGURE_NAMES = {stem + ext for stem in (
    "bat_vertical_v16_transfer_domain", "bat_vertical_v16_taxon_contributions") for ext in (".png", ".pdf")}
SOURCE_INPUTS = {
    "data": "inputs/v13/capture_jdf_diet_n5.csv",
    "design_manifest": "inputs/v15/design_manifest.json",
    **{"v15_" + name: "readback/" + name + suffix for name, suffix in (
        ("row_predictions", ".csv"), ("reference_row_predictions", ".csv"),
        ("scoring_receipt", ".json"), ("numerical_readback", ".json"),
        ("model_scores", ".csv"), ("model_comparison", ".csv"),
        ("reference_model_comparison", ".csv"))},
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(BLOCK), b""):
            result.update(block)
    return result.hexdigest()


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def json_bytes(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def safe_relative(name):
    path = PurePosixPath(name)
    require(isinstance(name, str) and bool(name) and not path.is_absolute()
            and not any(p in {".", ".."} for p in name.split("/"))
            and "\\" not in name and not any(":" in p for p in path.parts)
            and not any(ord(c) < 32 or ord(c) == 127 for c in name)
            and path.as_posix() == name, "Unsafe relative member name")
    return name


def checked_path(folder, name):
    safe_relative(name)
    candidate = folder / name
    require(candidate.is_file() and not candidate.is_symlink(), "Missing or linked payload: " + name)
    require(candidate.resolve().is_relative_to(folder.resolve()), "Payload escaped its source directory")
    return candidate


def check_pins(folder, pins, expected=None):
    require(isinstance(pins, dict), "Expected a SHA256 map")
    if expected is not None:
        require(set(pins) == set(expected), "Pinned file roster differs")
    for name, value in pins.items():
        require(re.fullmatch(r"[0-9a-f]{64}", value) is not None, "Invalid SHA256")
        require(sha(checked_path(folder, name)) == value, "Pinned bytes differ: " + name)


def check_output_records(folder, mapping, expected):
    require(set(mapping) == set(expected), "Presentation output roster differs")
    for name, record in mapping.items():
        path = checked_path(folder, name)
        require(record["sha256"] == sha(path) and record["bytes"] == path.stat().st_size,
                "Presentation output changed: " + name)


def verified_sources(folder, freeze_commit):
    contract = load(checked_path(folder, "CONTRACT.json"))
    require(contract["status"] in {"FROZEN_FOR_RETROSPECTIVE_DIAGNOSTICS",
                                   "FROZEN_METHODS_WITH_DOCUMENTED_VERIFIER_PARSER_CORRECTION"},
            "Contract is not frozen")
    require(contract["recovered_common_archive_sha256"] == SOURCE_SHA, "Wrong source archive contract")
    code_pins = {
        "run_transfer_diagnostics.py": contract["source_code_sha256"],
        "verify_transfer_diagnostics.py": contract["independent_verifier_sha256"],
        "OUTPUT_SCHEMA.json": contract["output_schema_sha256"],
        "DESIGN_ja.md": contract["design_document_sha256"],
        **contract["preanalysis_validation_pins"],
    }
    check_pins(folder, code_pins)
    check_pins(folder, contract.get("post_freeze_validation_pins", {}))
    if contract["status"] == "FROZEN_METHODS_WITH_DOCUMENTED_VERIFIER_PARSER_CORRECTION":
        require(re.fullmatch(r"[0-9a-f]{40}", contract["original_method_freeze_commit"]) is not None
                and "VERIFIER_PARSER_CORRECTION.json" in contract.get("post_freeze_validation_pins", {}),
                "Documented parser correction or original method freeze is missing")
    for name in ("build_repro_package.py", "README_REPRODUCE_JA.md", "requirements.txt",
                 "plot_transfer_diagnostics.py", "build_result_report.py"):
        checked_path(folder, name)
    require(sha(folder / "build_repro_package.py") == sha(__file__), "Packager source differs from bundled source")
    readback = folder / "readback"
    score = load(checked_path(readback, "diagnostics_receipt.json"))
    independent = load(checked_path(readback, "numerical_readback.json"))
    require(score["status"] == "COMPLETE_RETROSPECTIVE_TRANSFER_DOMAIN_DIAGNOSTICS", "Producer incomplete")
    require(independent["status"] == "PASS_INDEPENDENT_TRANSFER_DOMAIN_DIAGNOSTICS", "Independent PASS required")
    schema = load(folder / "OUTPUT_SCHEMA.json")
    canonical = set(schema["files"]) - {"diagnostics_receipt.json"}
    require(len(canonical) == 11, "Canonical output census changed")
    check_pins(readback, score["outputs"], canonical)
    require(independent["verified_output_pins"] == score["outputs"], "Independent output pins differ")
    require(independent["producer_receipt_sha256"] == sha(readback / "diagnostics_receipt.json"),
            "Independent receipt is linked to another producer receipt")
    for field, value in (("producer_sha256", code_pins["run_transfer_diagnostics.py"]),
                         ("contract_sha256", sha(folder / "CONTRACT.json")),
                         ("output_schema_sha256", code_pins["OUTPUT_SCHEMA.json"]),
                         ("freeze_commit", freeze_commit), ("input_pins", contract["input_pins"])):
        require(score[field] == independent[field] == value, "Scientific receipt pin differs: " + field)
    require(independent["verifier_sha256"] == code_pins["verify_transfer_diagnostics.py"], "Verifier source pin differs")
    require(score["counts"] == independent["counts"] and len(score["counts"]) == 10, "Output row census differs")
    require(score["model_fitted"] is False and independent["model_fitted"] is False
            and score["new_independent_ecological_holdouts"] == independent["new_independent_ecological_holdouts"] == 0,
            "Retrospective diagnostic scope changed")

    figures = readback / "figures"
    figure = load(checked_path(figures, "FIGURE_RECEIPT.json"))
    report = load(checked_path(readback, "REPORT_RECEIPT.json"))
    require(figure["status"] == "PLOTTED_INDEPENDENTLY_VERIFIED_V16_DIAGNOSTICS", "Figures incomplete")
    require(report["status"] == "REPORTED_INDEPENDENTLY_VERIFIED_V16_DIAGNOSTICS", "Report incomplete")
    for receipt in (figure, report):
        for field, path in (("contract_sha256", folder / "CONTRACT.json"),
                            ("diagnostics_receipt_sha256", readback / "diagnostics_receipt.json"),
                            ("numerical_readback_sha256", readback / "numerical_readback.json")):
            require(receipt[field] == sha(path), "Presentation receipt pin differs: " + field)
        check_pins(readback, receipt["input_pins"])
    require(figure["plotter_sha256"] == sha(folder / "plot_transfer_diagnostics.py"), "Plotter source changed")
    require(report["generator_sha256"] == sha(folder / "build_result_report.py")
            and report["freeze_commit"] == freeze_commit, "Report source or freeze commit changed")
    require({"forest_contrasts.csv", "forest_associations.csv", "group_contributions.csv"}
            <= set(figure["input_pins"]), "Figure inputs incomplete")
    require({"forest_associations.csv", "model_calibration.csv", "group_contributions.csv", "score_discordance.csv",
             "figures/FIGURE_RECEIPT.json"} <= set(report["input_pins"]), "Report inputs incomplete")
    check_output_records(figures, figure["outputs"], FIGURE_NAMES)
    check_output_records(readback, report["outputs"], {"RESULTS_JA.md"})
    return contract, score, independent


def source_archive_checks(path, contract, score):
    require(path.name == SOURCE_NAME and path.stat().st_size == SOURCE_BYTES and sha(path) == SOURCE_SHA,
            "Exact recovered v15 common archive is required")
    require(set(contract["input_pins"]) == set(SOURCE_INPUTS), "Nine source input pins are required")
    with zipfile.ZipFile(path) as archive:
        entries = archive.infolist()
        names = [item.filename for item in entries]
        require(len(names) == len(set(names)), "Duplicate nested ZIP member")
        for item in entries:
            safe_relative(item.filename.rstrip("/"))
            require(not stat.S_ISLNK(item.external_attr >> 16), "Linked nested ZIP member")
        require(archive.testzip() is None, "Nested ZIP CRC check failed")
        pins = {}
        for key, suffix in SOURCE_INPUTS.items():
            name = SOURCE_ROOT + "/" + suffix
            pins[key] = hashlib.sha256(archive.read(name)).hexdigest()
        require(pins == contract["input_pins"], "Nested source input hashes differ from the frozen contract")
        prior_score = json.loads(archive.read(SOURCE_ROOT + "/readback/scoring_receipt.json"))
        prior_independent = json.loads(archive.read(SOURCE_ROOT + "/readback/numerical_readback.json"))
        require(prior_score["status"] == "COMPLETE_RETROSPECTIVE_TRAIT_BLOCK_ABLATION"
                and prior_independent["status"] == "PASS_ALL_216_FITS_AND_PAIRED_TRAIT_BLOCK_SCORES"
                and prior_independent["fits_verified"] == 216, "Prior v15 verification is incomplete")
        require(prior_score["outputs"] == prior_independent["verified_score_outputs"]
                == score["v15_verified_score_outputs"], "Prior v15 output hash links differ")
        for name, pin in prior_score["outputs"].items():
            safe_relative(name)
            require(hashlib.sha256(archive.read(SOURCE_ROOT + "/readback/" + name)).hexdigest() == pin,
                    "Nested v15 score output differs: " + name)
    return {"filename": SOURCE_NAME, "sha256": SOURCE_SHA, "bytes": SOURCE_BYTES,
            "members": len(entries), "crc_readback": "passed", "input_pins": pins,
            "preservation": "Exact immutable v15 common ZIP, including its historical execution logs"}


def portable_text(path):
    if path.suffix not in TEXT_SUFFIXES:
        return
    text = path.read_text(encoding="utf-8")
    local_root = re.compile("/" + r"(?:workspace|home|Users|mnt|tmp)/[^\s\"'<>]+")
    private_link = re.compile(r"https://chatgpt\.com/library\?file_id=|\bfile[-_][A-Za-z0-9]{16,}\b")
    windows_path = re.compile(r"\b[A-Za-z]:\\(?:Users|Temp|workspace)\\")
    require(not any(pattern.search(text) for pattern in (local_root, private_link, windows_path)),
            "Nonportable local path or private file identifier in payload: " + path.name)


def gather(folder, source_archive):
    payload = {"README_REPRODUCE_JA.md": folder / "README_REPRODUCE_JA.md",
               "source/" + SOURCE_NAME: source_archive}
    ignored = 0
    for path in sorted(folder.rglob("*")):
        relative = path.relative_to(folder)
        if any(part in IGNORED_PARTS for part in relative.parts):
            ignored += int(path.is_file())
            continue
        require(not path.is_symlink(), "Linked files or directories are not packaged")
        if not path.is_file():
            continue
        if path.suffix not in PAYLOAD_SUFFIXES or path.suffix == ".log":
            ignored += 1
            continue
        portable_text(path)
        if relative.parts[0] == "readback":
            destination = "v16/" + relative.as_posix()
        else:
            destination = "v16/code/" + relative.as_posix()
        safe_relative(destination)
        require(destination not in payload, "Duplicate package payload")
        payload[destination] = path
    return payload, ignored


def inventory(payload):
    return {name: {"sha256": sha(path), "bytes": path.stat().st_size}
            for name, path in sorted(payload.items())}


def write_and_readback(destination, payload, records, manifest_bytes, checksum_bytes):
    all_records = dict(records)
    generated = {"MANIFEST.json": manifest_bytes, "SHA256SUMS.txt": checksum_bytes}
    for name, data in generated.items():
        all_records[name] = {"sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}
    with zipfile.ZipFile(destination, mode="x", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for name in sorted(all_records):
            full_name = ARCHIVE_ROOT + "/" + safe_relative(name)
            item = zipfile.ZipInfo(full_name, date_time=(2026, 12, 15, 0, 0, 0))
            item.external_attr = (stat.S_IFREG | 0o644) << 16
            item.compress_type = zipfile.ZIP_STORED if name.startswith("source/") else zipfile.ZIP_DEFLATED
            if name in generated:
                archive.writestr(item, generated[name])
            else:
                digest, count = hashlib.sha256(), 0
                with payload[name].open("rb") as source, archive.open(item, "w") as target:
                    for block in iter(lambda: source.read(BLOCK), b""):
                        digest.update(block)
                        count += len(block)
                        target.write(block)
                require(digest.hexdigest() == records[name]["sha256"] and count == records[name]["bytes"],
                        "Payload changed while writing: " + name)
    with zipfile.ZipFile(destination) as archive:
        require(archive.testzip() is None, "Final ZIP CRC readback failed")
        require(set(archive.namelist()) == {ARCHIVE_ROOT + "/" + name for name in all_records}
                and len(archive.namelist()) == len(all_records), "Final ZIP member census differs")
        for name, record in all_records.items():
            digest, count = hashlib.sha256(), 0
            with archive.open(ARCHIVE_ROOT + "/" + name) as member:
                for block in iter(lambda: member.read(BLOCK), b""):
                    digest.update(block)
                    count += len(block)
            require(digest.hexdigest() == record["sha256"] and count == record["bytes"],
                    "Final ZIP byte readback failed: " + name)
    return all_records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v16-dir", type=Path, required=True)
    parser.add_argument("--source-archive", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--freeze-commit", required=True)
    parser.add_argument("--results-commit", required=True)
    args = parser.parse_args()
    for commit in (args.freeze_commit, args.results_commit):
        require(re.fullmatch(r"[0-9a-f]{40}", commit) is not None, "Full Git commit hashes are required")
    require(not args.out_dir.exists() and not args.out_dir.is_symlink(), "Output destination already exists")
    folder, source_archive, out = args.v16_dir.resolve(), args.source_archive.resolve(), args.out_dir.resolve()
    require(folder.is_dir() and source_archive.is_file(), "Source paths are missing")
    require(not out.is_relative_to(folder), "Output directory must be outside the v16 source tree")
    contract, score, independent = verified_sources(folder, args.freeze_commit)
    prior = source_archive_checks(source_archive, contract, score)
    payload, ignored = gather(folder, source_archive)
    records = inventory(payload)
    manifest = {
        "schema_version": "batverticaldb_v16_repro_package_v1", "archive_root": ARCHIVE_ROOT,
        "date_jst": "2026-12-15", "freeze_commit": args.freeze_commit, "results_commit": args.results_commit,
        "original_method_freeze_commit": contract.get("original_method_freeze_commit", args.freeze_commit),
        "source_repo": contract["source_repo"], "source_branch": contract["source_branch"],
        "analysis_role": "Retrospective diagnostics of already exposed development predictions",
        "model_fitted": False, "new_independent_ecological_holdouts": 0,
        "producer_sha256": score["producer_sha256"], "verifier_sha256": independent["verifier_sha256"],
        "contract_sha256": score["contract_sha256"], "builder_sha256": sha(__file__),
        "canonical_output_pins": score["outputs"], "counts": score["counts"], "input_pins": contract["input_pins"],
        "independent_status": independent["status"], "source_archive": prior,
        "payload_files": records, "payload_file_count": len(records), "ignored_file_count": ignored,
        "privacy_policy": "New v16 payload excludes caches/logs and rejects local workspace paths or private file identifiers; the nested historical v15 ZIP is preserved exactly",
        "checksum_policy": "Manifest lists every payload; SHA256SUMS also hashes MANIFEST.json and excludes itself; every ZIP member is CRC and SHA256 checked after writing",
    }
    manifest_bytes = json_bytes(manifest)
    checksums = {name: record["sha256"] for name, record in records.items()}
    checksums["MANIFEST.json"] = hashlib.sha256(manifest_bytes).hexdigest()
    checksum_bytes = "".join(f"{pin}  {name}\n" for name, pin in sorted(checksums.items())).encode("utf-8")
    out.mkdir(parents=True, exist_ok=False)
    archive_path = out / ARCHIVE_NAME
    all_records = write_and_readback(archive_path, payload, records, manifest_bytes, checksum_bytes)
    require(inventory(payload) == records, "Source payload changed during packaging")
    receipt = {
        "status": "PACKAGED_INDEPENDENTLY_VERIFIED_V16_DIAGNOSTICS",
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(), "archive_filename": ARCHIVE_NAME,
        "archive_sha256": sha(archive_path), "archive_bytes": archive_path.stat().st_size,
        "archive_root": ARCHIVE_ROOT, "member_count": len(all_records),
        "freeze_commit": args.freeze_commit, "results_commit": args.results_commit,
        "original_method_freeze_commit": contract.get("original_method_freeze_commit", args.freeze_commit),
        "builder_sha256": sha(__file__), "manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
        "checksums_sha256": hashlib.sha256(checksum_bytes).hexdigest(),
        "source_archive_sha256": SOURCE_SHA, "source_archive_bytes": SOURCE_BYTES,
        "diagnostics_receipt_sha256": sha(folder / "readback/diagnostics_receipt.json"),
        "numerical_readback_sha256": sha(folder / "readback/numerical_readback.json"),
        "figure_receipt_sha256": sha(folder / "readback/figures/FIGURE_RECEIPT.json"),
        "report_receipt_sha256": sha(folder / "readback/REPORT_RECEIPT.json"),
        "archive_crc_readback": "passed", "every_member_sha256_readback": "passed",
        "independent_status": independent["status"], "model_fitted": False,
        "new_independent_ecological_holdouts": 0,
    }
    with (out / "PACKAGE_RECEIPT.json").open("xb") as handle:
        handle.write(json_bytes(receipt))
    print(json.dumps(receipt, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
