"""Recover pinned historical inputs for the four northern R50 comparisons.

Usage: python north/input/prepare.py [--out DIRECTORY] [--verify-only]
Requires read access to GitHub Actions artifacts while they remain available.
Supply GH_TOKEN/GITHUB_TOKEN or log in with the GitHub CLI. Validated ZIPs may
also be placed in DIRECTORY beforehand (see input_manifest.json).
"""
import argparse
import base64
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import stat
import subprocess
from tempfile import NamedTemporaryFile
import urllib.error
import urllib.request
import zipfile


def sha256_file(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def git_blob_sha1(data):
    header = b'blob ' + str(len(data)).encode() + b'\0'
    return hashlib.sha1(header + data).hexdigest()


class DropRedirectCredentials(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args):
        request = super().redirect_request(*args)
        if request:
            request.remove_header('Authorization')
        return request


def download(url):
    token = os.environ.get('GH_TOKEN') or os.environ.get('GITHUB_TOKEN')
    if not token and shutil.which('gh'):
        value = subprocess.run(['gh', 'auth', 'token'], capture_output=True,
                               text=True, check=False)
        token = value.stdout.strip() if value.returncode == 0 else None
    headers = {'Accept': 'application/vnd.github+json',
               'User-Agent': 'batter-northern-transfer-replay',
               'X-GitHub-Api-Version': '2022-11-28'}
    if token:
        headers['Authorization'] = 'Bearer ' + token
    request = urllib.request.Request(url, headers=headers)
    opener = urllib.request.build_opener(DropRedirectCredentials())
    try:
        with opener.open(request, timeout=120) as response:
            return response.read()
    except urllib.error.HTTPError as error:
        raise RuntimeError(f'GitHub HTTP {error.code} for {url}. '
                           'Check artifact availability and read access.') from None


def atomic_save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as out:
        temporary = Path(out.name)
        out.write(data)
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def stage_sources(root, manifest, api, verify_only):
    for source in manifest['source_files']:
        path = root / 'src' / Path(source['path']).name
        pin = source['git_blob_sha1']
        if path.exists() and git_blob_sha1(path.read_bytes()) == pin:
            continue
        if verify_only:
            raise ValueError(f'Missing or changed source: {path}')
        blob = json.loads(download(f'{api}/git/blobs/{pin}'))
        if blob['encoding'] != 'base64' or blob['sha'] != pin:
            raise ValueError(f'Unexpected Git blob for {source["path"]}')
        data = base64.b64decode(blob['content'])
        if git_blob_sha1(data) != pin:
            raise ValueError(f'Source hash mismatch: {source["path"]}')
        atomic_save(path, data)


def stage_artifact(root, artifact, api, verify_only):
    archive = root / (artifact['directory'] + '.zip')
    pin = artifact['sha256']
    if not archive.is_file() or sha256_file(archive) != pin:
        if verify_only:
            raise ValueError(f'Missing or changed ZIP: {archive}')
        data = download(f'{api}/actions/artifacts/{artifact["artifact_id"]}/zip')
        if len(data) != artifact['size_bytes'] or hashlib.sha256(data).hexdigest() != pin:
            raise ValueError(f'Archive mismatch: {archive.name}')
        atomic_save(archive, data)
    destination = root / artifact['directory']
    with zipfile.ZipFile(archive) as z:
        for member in z.infolist():
            path = PurePosixPath(member.filename)
            if path.is_absolute() or '..' in path.parts or stat.S_ISLNK(member.external_attr >> 16):
                raise ValueError('Unexpected member path in historical archive')
            if member.is_dir():
                continue
            out = destination.joinpath(*path.parts)
            data = z.read(member)
            if out.is_file() and out.read_bytes() == data:
                continue
            if verify_only:
                raise ValueError(f'Missing or changed extracted member: {out}')
            atomic_save(out, data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    here = Path(__file__).resolve().parent
    parser.add_argument('--out', type=Path, default=here)
    parser.add_argument('--verify-only', action='store_true')
    args = parser.parse_args()
    manifest = json.loads((here / 'input_manifest.json').read_text())
    api = 'https://api.github.com/repos/' + manifest['repository']
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=True)
    stage_sources(root, manifest, api, args.verify_only)
    for artifact in manifest['artifacts']:
        stage_artifact(root, artifact, api, args.verify_only)
    print(f"Verified {len(manifest['source_files'])} immutable source blobs and "
          f"{len(manifest['artifacts'])} complete Actions ZIPs with all extracted members.")


if __name__ == '__main__':
    main()
