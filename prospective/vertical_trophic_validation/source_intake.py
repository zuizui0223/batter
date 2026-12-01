"""Public publisher source intake only; no outcome parsing or model fitting."""
import hashlib, json, re, html
from pathlib import Path
from urllib.parse import urljoin, urlparse
import requests
PAGE = "https://www.sciencedirect.com/science/article/pii/S0378112726008807"
PII = "S0378112726008807"
DOI = "10.1016/j.foreco.2026.124382"
OUT = Path("vertical_trophic_source")
OUT.mkdir(exist_ok=True)
receipt = {"doi": DOI, "publisher_page": PAGE, "status": "START", "requests": [], "files": []}
def save():
    (OUT / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
def fetch(url, cap):
    with requests.get(url, timeout=(15, 45), stream=True) as r:
        entry = {"requested_url": url, "status": r.status_code,
                 "final_host": urlparse(r.url).hostname,
                 "content_type": r.headers.get("Content-Type")}
        receipt["requests"].append(entry); save()
        r.raise_for_status()
        if urlparse(r.url).scheme != "https":
            raise ValueError("non-HTTPS final URL")
        data = bytearray()
        for chunk in r.iter_content(65536):
            data.extend(chunk)
            if len(data) > cap: raise ValueError("size cap exceeded")
        return bytes(data), entry
def main():
    raw, _ = fetch(PAGE, 10 * 1024**2)
    page = html.unescape(raw.decode("utf-8", errors="replace"))
    if DOI not in page and PII not in page:
        raise ValueError("publisher identity not verified")
    # Use only explicitly linked supplement URLs from publisher HTML.
    # No invented file extensions, credentials, browser spoofing, or access bypass.
    page = page.replace("\\/", "/").replace("\\u002F", "/").replace("\\u0026", "&")
    pattern = r'(?:https?://[^"\s<>]+)?/[^"\s<>]*' + PII + r'-mmc[0-9]+\.[A-Za-z0-9]+'
    links = sorted(set(urljoin(PAGE, v) for v in re.findall(pattern, page, re.I)))
    links = [u for u in links if urlparse(u).scheme == "https"
             and urlparse(u).hostname in {"ars.els-cdn.com", "www.sciencedirect.com", "sciencedirect.com"}]
    receipt["discovered_supplement_urls"] = links
    receipt["publisher_mentions_supplements"] = bool(re.search(r"Supplementary", page, re.I))
    save()
    if not links or len(links) > 8:
        raise ValueError("explicit supplement inventory absent or ambiguous")
    for url in links:
        raw, entry = fetch(url, 25 * 1024**2)
        if len(raw) == 0 or raw.lstrip().lower().startswith((b"<!doctype html", b"<html")):
            raise ValueError("not a supplement file")
        name = Path(urlparse(url).path).name
        if not re.fullmatch(r"1-s2\.0-" + PII + r"-mmc\d+\.[A-Za-z0-9]+", name, re.I):
            raise ValueError("unverified filename")
        # Raw bytes are kept in the workflow artifact for local source verification only.
        (OUT / name).write_bytes(raw)
        receipt["files"].append({"name": name, "url": url, "bytes":len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(), "signature_hex": raw[:8].hex(),
            "mime": entry["content_type"]})
        save()
    receipt["status"] = "SOURCE_BYTES_RECEIVED_REQUIRES_SCHEMA_AND_LICENSE_REVIEW"
if __name__ == "__main__":
    save()
    try:
        main()
    except Exception as e:
        receipt["status"] = "SOURCE_STOP"
        receipt["error"] = f"{type(e).__name__}: {str(e)[:300]}"
    finally:
        save()
        print(receipt["status"], flush=True)
