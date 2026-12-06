"""B64B: one normal GET per pinned public file, then schema-only inspection.

Usage: python stage_b64b_public_source_recovery.py OUTPUT_DIRECTORY
       python stage_b64b_public_source_recovery.py --self-test
Dependencies: requests; scipy (including its numpy dependency) for MAT schema.
No source failure changes support gates or causes an ecological effect fit.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import re
import warnings
from urllib.parse import urlsplit, urlunsplit
import xml.etree.ElementTree as ET
import zipfile


CAP = 128 * 1024 * 1024
TABLE_CAP = 16 * 1024 * 1024
SMALL_CSV_CAP = 1024 * 1024
TIMEOUT = (15, 60)
INPUT = Path(__file__).with_name("B64B_PUBLIC_SOURCE_INPUT.json")
PUBLIC_HOSTS = {"data.mendeley.com", "datadryad.org"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def write_json(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")


def public_url(url):
    """Do not print temporary redirect query tokens."""
    u = urlsplit(url)
    return urlunsplit((u.scheme, u.netloc, u.path, "", ""))


def validate_sources(document):
    require(document["stage"] == "B64B" and document["source_cap_bytes"] == CAP, "fixed source scope")
    sources = document["sources"]
    require(len(sources) == 3, "exactly three frozen files")
    require(len({s["id"] for s in sources}) == len(sources), "unique source IDs")
    require(len({s["download_url"] for s in sources}) == len(sources), "one entry per URL")
    for s in sources:
        require(bool(re.fullmatch(r"[a-z0-9_]+", s["id"])), "safe source ID")
        require(Path(s["filename"]).name == s["filename"], "plain source filename")
        require(s["kind"] in {"mat", "kmz", "zip"}, "known inspection type")
        require(isinstance(s["expected_size"], int) and 0 < s["expected_size"] <= CAP, "source size cap")
        require(bool(re.fullmatch(r"[0-9a-f]{64}", s["expected_sha256"])), "official SHA256 pin")
        u = urlsplit(s["download_url"])
        require(u.scheme == "https" and u.hostname in PUBLIC_HOSTS and not u.username, "public HTTPS source")
    return sources


def reject_markup(prefix):
    lower = prefix.lstrip(b"\xef\xbb\xbf \r\n\t").lower()
    require(not lower.startswith((b"<!doctype", b"<html", b"<?xml", b"{\"error")), "markup/error response is not original binary")


def archive_inventory(path):
    with zipfile.ZipFile(path) as z:
        entries = z.infolist()
        require(len(entries) <= 2000, "archive member count cap")
        require(sum(e.file_size for e in entries) <= CAP, "archive expanded size cap")
        for e in entries:
            p = PurePosixPath(e.filename)
            require(not p.is_absolute() and ".." not in p.parts and "\\" not in e.filename,
                    "unsafe archive path")
            require(not (e.flag_bits & 1), "encrypted archive member")
        require(z.testzip() is None, "archive CRC failure")
        return [{"name": e.filename, "bytes": e.file_size, "compressed_bytes": e.compress_size,
                 "directory": e.is_dir()} for e in entries]


def kml_schema(data):
    require(len(data) <= TABLE_CAP, "KML parse size cap")
    require(b"<!DOCTYPE" not in data.upper(), "KML DTD not inspected")
    root = ET.fromstring(data)
    local = lambda tag: tag.rsplit("}", 1)[-1]
    modes, fields, dimensions = set(), set(), Counter()
    n_coordinates = 0
    for e in root.iter():
        tag = local(e.tag)
        if tag == "altitudeMode":
            modes.add((e.text or "").strip())
        if tag in {"Data", "SimpleData", "SimpleField"} and "name" in e.attrib:
            fields.add(e.attrib["name"])
        if tag == "coordinates":
            n_coordinates += 1
            for item in (e.text or "").split():
                dimensions[len(item.split(","))] += 1
    return {
        "root_element": local(root.tag),
        "element_counts": dict(Counter(local(e.tag) for e in root.iter())),
        "extended_data_field_names": sorted(fields),
        "altitude_mode_present": bool(modes), "explicit_altitude_modes": sorted(modes),
        "coordinate_elements": n_coordinates,
        "coordinate_tuple_dimensions": {str(k): v for k, v in sorted(dimensions.items())},
        "height_interpretation": "None. No default altitude mode imputed; coordinates are not measured crop/feeding height.",
    }


def table_schema(data, name):
    require(len(data) <= TABLE_CAP, "tabular schema size cap")
    try:
        text, encoding = data.decode("utf-8-sig"), "utf-8-sig"
    except UnicodeDecodeError:
        text, encoding = data.decode("latin-1"), "latin-1 reversible byte decoding"
    if not text.strip():
        return {"status": "EMPTY", "columns": [], "citation_metadata_candidate": False}
    try:
        dialect = csv.Sniffer().sniff(text[:8192], delimiters=",;\t|")
        delimiter = dialect.delimiter
    except csv.Error:
        delimiter = "\t" if name.lower().endswith(".tsv") else ","
    reader = csv.reader(io.StringIO(text), delimiter=delimiter)
    fields = next(reader)
    require(len(fields) <= 500 and all(len(f) <= 1000 for f in fields), "tabular header cap")
    bibliographic = [f for f in fields if re.search(r"citation|reference|bibliograph|doi|publication|journal|author|title", f, re.I)]
    join_fields = [f for f in fields if re.search(r"study|network|net[._ ]?id|site|campaign|sampl|method", f, re.I)]
    return {
        "status": "HEADER_INSPECTED", "encoding": encoding, "delimiter": delimiter,
        "columns": fields, "duplicate_headers": len(fields) != len(set(fields)),
        "bibliographic_like_columns": bibliographic, "study_join_like_columns": join_fields,
        "citation_metadata_candidate": bool(bibliographic),
        "complete_citations_verified": False,
        "join_semantics_verified": False,
    }


def zip_schema(path, kind, out):
    inventory = archive_inventory(path)
    result = {"archive_crc": "PASS", "members": inventory, "tables": [], "kml": [],
              "extracted_metadata_candidates": [], "complete_citations_verified": False}
    with zipfile.ZipFile(path) as z:
        for entry in inventory:
            name = entry["name"]
            suffix = PurePosixPath(name).suffix.lower()
            if entry["directory"] or entry["bytes"] > TABLE_CAP:
                continue
            if suffix == ".kml":
                try:
                    result["kml"].append({"member": name, **kml_schema(z.read(name))})
                except Exception as e:
                    result["kml"].append({"member": name, "status": "SCHEMA_STOP", "error": str(e)[:300]})
            elif suffix in {".csv", ".tsv"}:
                try:
                    data = z.read(name)
                    info = {"member": name, "sha256": digest(data), **table_schema(data, name)}
                    result["tables"].append(info)
                    if suffix == ".csv" and info["citation_metadata_candidate"] and len(data) <= SMALL_CSV_CAP:
                        safe = re.sub(r"[^A-Za-z0-9_.-]", "_", PurePosixPath(name).name)
                        target = out / "citation_metadata_candidates" / (str(len(result["extracted_metadata_candidates"])) + "_" + safe)
                        target.parent.mkdir(parents=True, exist_ok=True)
                        target.write_bytes(data)
                        result["extracted_metadata_candidates"].append({"member": name, "path": str(target),
                                                                      "bytes": len(data), "sha256": digest(data),
                                                                      "complete_citations_verified": False})
                except Exception as e:
                    result["tables"].append({"member": name, "status": "SCHEMA_STOP", "error": str(e)[:300]})
    inspected = sum(t.get("status") == "HEADER_INSPECTED" for t in result["tables"])
    inspected += sum(t.get("status") != "SCHEMA_STOP" for t in result["kml"])
    errors = sum(t.get("status") == "SCHEMA_STOP" for t in result["tables"] + result["kml"])
    result["schema_status"] = ("SCHEMA_PARTIAL_MEMBER_ERRORS" if errors else
                               "SCHEMA_INSPECTED" if inspected else "SCHEMA_PARTIAL_NO_SUPPORTED_TABLE")
    if kind == "kmz" and not result["kml"]:
        result["schema_status"] = "SCHEMA_PARTIAL_NO_KML"
    return result


def mat_schema(path):
    import numpy as np
    from scipy.io import loadmat, whosmat

    result = {"variables": [], "struct_fields": [], "recognized_column_name_fields": [],
              "opaque_objects": [], "schema_status": "SCHEMA_INSPECTED", "warnings": []}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result["variables"] = [{"name": n, "shape": list(shape), "matlab_class": kind}
                               for n, shape, kind in whosmat(path)]
        values = loadmat(path, struct_as_record=False, squeeze_me=True)
        seen = set()
        budget = [1000]

        def strings(value):
            if isinstance(value, (str, np.str_)):
                return [str(value)]
            if isinstance(value, np.ndarray) and value.size <= 200:
                return [str(v) for v in value.flat if isinstance(v, (str, np.str_))]
            return []

        def walk(value, key, depth=0):
            if depth > 8 or budget[0] <= 0 or id(value) in seen:
                return
            seen.add(id(value)); budget[0] -= 1
            type_name = type(value).__name__
            if type_name in {"MatlabOpaque", "MatlabObject"}:
                result["opaque_objects"].append({"path": key, "python_type": type_name,
                                                "matlab_class": str(getattr(value, "classname", "unknown"))})
            names = getattr(value, "_fieldnames", None)
            if names:
                result["struct_fields"].append({"path": key, "fields": list(names)})
                for name in names:
                    child = getattr(value, name)
                    if name.casefold() in {"variablenames", "varnames", "columns", "colnames"}:
                        result["recognized_column_name_fields"].append({"path": key + "." + name,
                                                                       "string_values": strings(child)})
                    walk(child, key + "." + name, depth + 1)
            elif isinstance(value, np.ndarray):
                if value.dtype.names:
                    result["struct_fields"].append({"path": key, "fields": list(value.dtype.names)})
                    for name in value.dtype.names:
                        walk(value[name], key + "." + name, depth + 1)
                elif value.dtype.kind == "O":
                    for i, child in enumerate(value.flat):
                        if i >= 20:
                            break
                        walk(child, key + "[" + str(i) + "]", depth + 1)

        for name, value in values.items():
            if not name.startswith("__"):
                walk(value, name)
        result["warnings"] = [str(w.message)[:300] for w in caught]
    if result["opaque_objects"] or not result["recognized_column_name_fields"]:
        result["schema_status"] = "SCHEMA_PARTIAL_MAT_COLUMNS_NOT_FULLY_RESOLVED"
    result["height_interpretation"] = "None. Variable/field names only; no numeric movement or food-use effect calculated."
    return result


def recover(source, out):
    import requests
    from requests.adapters import HTTPAdapter

    folder = out / source["id"]
    folder.mkdir(parents=True, exist_ok=True)
    temporary = folder / (source["filename"] + ".part")
    final = folder / source["filename"]
    result = {"source": source, "status": "SOURCE_STOP", "download_attempts": 0,
              "original_bytes_admitted": False, "effect_scoring": False}
    phase = "download"
    try:
        with requests.Session() as session:
            session.headers["User-Agent"] = "batter-B64B-public-source-audit/1.0"
            session.mount("https://", HTTPAdapter(max_retries=0))
            result["download_attempts"] = 1
            with session.get(source["download_url"], timeout=TIMEOUT, stream=True, allow_redirects=True) as response:
                result["http"] = response.status_code
                result["final_url_without_query"] = public_url(response.url)
                result["content_type"] = response.headers.get("Content-Type")
                result["redirects"] = [{"http": r.status_code, "url": public_url(r.url)} for r in response.history]
                if response.status_code != 200:
                    result["stop_reason"] = "HTTP_" + str(response.status_code)
                    return result
                h, total, prefix = hashlib.sha256(), 0, bytearray()
                with temporary.open("wb") as target:
                    for chunk in response.iter_content(65536):
                        if not chunk:
                            continue
                        if len(prefix) < 512:
                            prefix.extend(chunk[:512 - len(prefix)])
                            reject_markup(bytes(prefix))
                        total += len(chunk)
                        require(total <= CAP and total <= source["expected_size"], "download size cap or advertised size exceeded")
                        h.update(chunk); target.write(chunk)
                result["bytes"] = total
                result["sha256"] = h.hexdigest()
        phase = "integrity"
        require(total == source["expected_size"], "official byte-size mismatch")
        require(h.hexdigest() == source["expected_sha256"], "official SHA256 mismatch")
        if source["kind"] in {"zip", "kmz"}:
            archive_inventory(temporary)
            result["archive_crc"] = "PASS"
        temporary.replace(final)
        result.update(original_bytes_admitted=True, original_path=str(final), status="ORIGINAL_RECOVERED")
        phase = "schema"
        try:
            result["schema"] = mat_schema(final) if source["kind"] == "mat" else zip_schema(final, source["kind"], folder)
            result["status"] = ("ORIGINAL_RECOVERED_SCHEMA_AUDITED"
                                if result["schema"]["schema_status"] == "SCHEMA_INSPECTED"
                                else "ORIGINAL_RECOVERED_SCHEMA_PARTIAL")
        except Exception as e:
            result["status"] = "ORIGINAL_RECOVERED_SCHEMA_STOP"
            result["schema"] = {"schema_status": "SCHEMA_STOP", "error_type": type(e).__name__, "error": str(e)[:500]}
    except Exception as e:
        result.update(stop_phase=phase, stop_reason=type(e).__name__, error=str(e)[:500])
    finally:
        if temporary.exists():
            temporary.unlink()
    return result


def self_test():
    document = json.loads(INPUT.read_text(encoding="utf-8"))
    require(len(validate_sources(document)) == 3, "input validation")
    absent = kml_schema(b'<kml><Placemark><Point><coordinates>1,2,3</coordinates></Point></Placemark></kml>')
    require(not absent["altitude_mode_present"] and absent["coordinate_tuple_dimensions"] == {"3": 1}, "no default height inference")
    explicit = kml_schema(b'<kml><Point><altitudeMode>clampToGround</altitudeMode></Point></kml>')
    require(explicit["explicit_altitude_modes"] == ["clampToGround"], "explicit KML mode")
    citation = table_schema(b'study.id,citation,doi\n1,"Author, 2020",10.0/example\n', "references.csv")
    require(citation["citation_metadata_candidate"] and not citation["complete_citations_verified"], "candidate is not verified citation")
    try:
        reject_markup(b'  <!DOCTYPE html><html>blocked</html>')
    except ValueError:
        pass
    else:
        raise AssertionError("HTML admitted")
    bad = io.BytesIO()
    with zipfile.ZipFile(bad, "w") as z:
        z.writestr("../unexpected.csv", "a,b\n1,2\n")
    bad.seek(0)
    try:
        archive_inventory(bad)
    except ValueError:
        pass
    else:
        raise AssertionError("unsafe archive path admitted")
    return 6


def main(out, input_path):
    out.mkdir(parents=True, exist_ok=True)
    result = {"stage": "B64B", "status": "SOURCE_AUDIT_COMPLETE", "effect_scoring": False,
              "gate_changes": False, "timeout_connect_read_seconds": list(TIMEOUT),
              "source_cap_bytes": CAP, "sources": []}
    try:
        raw = input_path.read_bytes()
        result["input_sha256"] = digest(raw)
        sources = validate_sources(json.loads(raw))
        for source in sources:
            try:
                row = recover(source, out)
            except Exception as e:
                row = {"source": source, "status": "SOURCE_STOP", "original_bytes_admitted": False,
                       "stop_phase": "dependency_or_setup", "error_type": type(e).__name__, "error": str(e)[:500]}
            result["sources"].append(row)
            write_json(out / "result.json", result)
            print("B64B_SOURCE", json.dumps(row, ensure_ascii=False, allow_nan=False), flush=True)
    except Exception as e:
        result["input_status"] = "SOURCE_STOP"
        result["input_error"] = type(e).__name__ + ": " + str(e)[:500]
    result["original_files_admitted"] = sum(r.get("original_bytes_admitted", False) for r in result["sources"])
    result["source_stops"] = sum(r["status"] == "SOURCE_STOP" for r in result["sources"])
    result["limits"] = (
        "Download/schema audit only. HTTP failures are acquisition stops, not ecological nulls. "
        "No height, species linkage, citation completeness or independent-study identity inferred from file names. "
        "No ecological score or modification of the 8-L2/10-bat support gates."
    )
    write_json(out / "result.json", result)
    print("B64B_RESULT", json.dumps(result, ensure_ascii=False, allow_nan=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path, nargs="?")
    parser.add_argument("--sources", type=Path, default=INPUT)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        print("B64B_SELF_TEST", self_test())
    elif args.out is None:
        parser.error("output directory required")
    else:
        main(args.out, args.sources)
