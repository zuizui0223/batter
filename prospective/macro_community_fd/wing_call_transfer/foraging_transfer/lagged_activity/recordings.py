"""Read only the public ZIP directories, then match annotated filenames to tower/layer."""
from argparse import ArgumentParser
from hashlib import md5, sha256
from pathlib import Path, PurePosixPath
from urllib.parse import quote
from zipfile import ZipFile
import io
import json
import re

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
BASE = "https://zenodo.org/records/13883739/files/"
ARCHIVES = {**{"Above_Green_2018_04_" + s + ".zip": "above.green"
               for s in ["10-11", "12-13", "14-15", "16-17", "18-19"]},
            "Above_Red.zip": "above.red", "Below_Green.zip":"below.green", "Below_Red.zip":"below.red"}


class ZipDirectory(io.RawIOBase):
    """Seekable range reader. Never fetch a full audio archive."""
    def __init__(self, name):
        self.url = BASE + quote(name)
        self.pos = 0
        with self.fetch("0-0") as response:
            self.size = int(response.headers["Content-Range"].split("/")[1])

    def fetch(self, interval):
        r = requests.get(self.url, params={"download":"1", "cd_range":interval},
                         headers={"Range":"bytes=" + interval, "Accept-Encoding":"identity"},
                         stream=True, timeout=45)
        if r.status_code != 206 or not r.headers.get("Content-Range","").startswith("bytes " + interval + "/"):
            r.close()
            raise RuntimeError("Unverified byte range: " + interval + " at " + self.url)
        return r

    def seek(self, offset, whence=0):
        pos = {0:0, 1:self.pos, 2:self.size}[whence] + offset
        if pos < 0:
            raise OSError("Before start of ZIP")
        self.pos = pos
        return pos

    def tell(self):
        return self.pos

    def read(self, size=-1):
        end = self.size if size < 0 else min(self.size, self.pos + size)
        if end <= self.pos:
            return b""
        if end - self.pos > 32 * 1024**2:
            raise ValueError("Read exceeds ZIP directory budget")
        with self.fetch(f"{self.pos}-{end-1}") as r:
            data = r.content
        assert len(data) == end - self.pos
        self.pos = end
        return data


def archive_index():
    rows, manifest = [], []
    for name, position in ARCHIVES.items():
        reader = ZipDirectory(name)
        with ZipFile(reader) as archive:
            wavs = sorted({PurePosixPath(i.filename.replace(chr(92), "/")).name for i in archive.infolist()
                           if re.fullmatch(r"SM\d+__\d+__\d{8}_\d{6}\.wav",
                                           PurePosixPath(i.filename.replace(chr(92),"/")).name, re.I)})
        assert wavs
        rows.extend((wav, position) for wav in wavs)
        manifest.append(dict(archive=name, position=position, zip_bytes=reader.size, distinct_wavs=len(wavs),
                             serials=sorted({w.split("__")[0] for w in wavs}),
                             sorted_filenames_sha256=sha256("\n".join(wavs).encode()).hexdigest()))
    return pd.DataFrame(rows, columns=["file","position"]).drop_duplicates(), manifest


def check(ids, raw):
    pos = ids.POS + "." + ids.COLOR
    cols = ["file","species","buzz","position"]
    annot = ids.assign(file=ids["IN.FILE"], species=ids.MANUAL_ID.str.lower(), position=pos)[cols]
    old = raw.assign(file=raw["IN.FILE"], species=raw.MANUAL_ID.str.lower(), position=raw.Position_color)[cols]
    assert annot.value_counts().sort_index().equals(old.value_counts().sort_index())
    assert ids["SERIAL.NO"].eq(ids["IN.FILE"].str.split("__").str[0]).all()
    return annot


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source2024_csv", type=Path)
    parser.add_argument("source2020_csv", type=Path)
    args = parser.parse_args()
    assert md5(args.source2024_csv.read_bytes()).hexdigest() == "1f892d21bb2e8f7fa85a739636e6236f"
    obs = check(pd.read_csv(args.source2024_csv, encoding="latin1"), pd.read_csv(args.source2020_csv))
    index, manifest = archive_index()
    # Retain file membership and presence of recorded WAVs in each hour, not audio data.
    index["datetime"] = pd.to_datetime(index.file.str.extract(r"(\d{8}_\d{6})")[0], format="%Y%m%d_%H%M%S")
    counts = index.groupby(["position", index.datetime.dt.floor("h").rename("time")]).size().rename("wav_files")
    counts.to_csv(HERE / "archived_hours.csv")
    names = index.groupby("file").position.agg(lambda x:"|".join(sorted(x)))
    labels = obs[["file","position"]].drop_duplicates().merge(names.rename("archive_positions"), on="file", how="left")
    labels["unique_match"] = labels.position.eq(labels.archive_positions)
    labels.sort_values(["file","position"]).to_csv(HERE / "file_positions.csv.gz", index=False,
                                                 compression={"method":"gzip","mtime":0})
    totals = obs.merge(labels, on=["file","position"], validate="many_to_one").groupby(
        ["position","archive_positions"], dropna=False).size()
    receipt = dict(archives=manifest, annotation_rows=len(obs), unique_files=obs.file.nunique(),
                   files_labeled_in_two_positions=int(obs.groupby("file").position.nunique().gt(1).sum()),
                   position_crosswalk=[dict(source=a, archived=b if pd.notna(b) else None, rows=int(n))
                                       for (a,b),n in totals.items()])
    (HERE / "recording_audit.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
