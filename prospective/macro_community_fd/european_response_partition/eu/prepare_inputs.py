"""Restore the frozen files used by bootstrap.py, or verify locally cached originals.

An authenticated GitHub CLI is used only if a file is absent. Existing ZIPs and
source files can be provided in data/ and src/ to run this entirely offline.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import zipfile


HERE = Path(__file__).resolve().parent
MANIFEST = json.loads((HERE / "inputs.json").read_text())
REPO = MANIFEST["repo"]


def download(endpoint, path, offline, raw=False):
    if path.exists():
        return
    if offline:
        raise FileNotFoundError(path)
    args = ["gh", "api", endpoint]
    if raw:
        args.extend(["-H", "Accept: application/vnd.github.raw+json"])
    with tempfile.NamedTemporaryFile(dir=path.parent) as f:
        subprocess.run(args, stdout=f, check=True)
        f.flush()
        path.write_bytes(Path(f.name).read_bytes())


def prepare(offline=False):
    (HERE / "src").mkdir(exist_ok=True)
    (HERE / "data").mkdir(exist_ok=True)
    for record in MANIFEST["files"]:
        path = HERE / "src" / record["name"]
        endpoint = f"repos/{REPO}/contents/{MANIFEST['source_path']}/{path.name}?ref={MANIFEST['ref']}"
        download(endpoint, path, offline, raw=True)
        data = path.read_bytes()
        digest = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        if (len(data),digest)!=(record["size"],record["git_blob_sha1"]):
            raise ValueError(f"Git blob mismatch: {path.name}")
    for record in MANIFEST["artifacts"]:
        path = HERE / "data" / record["file"]
        download(f"repos/{REPO}/actions/artifacts/{record['id']}/zip", path, offline)
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != record["digest"].removeprefix("sha256:"):
            raise ValueError(f"SHA256 mismatch: {path.name}")
        destination = (HERE / "data" / record["destination"]).resolve()
        with zipfile.ZipFile(path) as archive:
            for item in archive.infolist():
                if (destination / item.filename).resolve().is_relative_to(destination) is False:
                    raise ValueError(f"unexpected member path: {item.filename}")
                archive.extract(item, destination)
        print(f"{path.name} SHA256 {digest}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline",action="store_true")
    prepare(parser.parse_args().offline)
