# Original local commit objects

`LOCAL_COMMIT_OBJECTS.json` preserves the exact bodies of the three local commits
that recorded the analysis protocol and inputs, implementation, and completed
results before connector publication. The bodies include the original tree,
parent, author, committer, timestamps, and complete commit message. They are
stored as both UTF-8 text and lossless base64; decoding either representation
produces identical bytes, including the final newline.

These are **local pre-publication freeze records**. Their metadata are not an
independently timestamped public preregistration and do not establish that the
underlying observations were previously unseen. The analysis protocol already
states that earlier results and source data were known.

## Original commits and trees

| Stage | Original local commit | Original tree |
|---|---|---|
| Protocol and input support | `c81d742b78b346ff6e3c1f6fe5f61a152d13f23a` | `830a03e50722fe2399654e18da63c3a334f590af` |
| Implementation | `c0e57899043a8ecad2493d401af785f7feebc401` | `0fdfc1fde06a74634a0f1e32b2298e540498f2a5` |
| Results and reports | `235ba99d287a0a1df4bcb7780b1226ee195d15d0` | `b0626ab1386f7f3778156ce96c918b0c4d701f02` |

The first commit's parent is
`f97d8e070eb8cf01b38bd92fba2f77bc80f0d124`. Each subsequent original commit
has the preceding original commit as its parent.

## Why publication commit identifiers differ

The available GitHub connector can create a commit for an exact Git tree, but
its commit-creation operation does not expose fields to preserve the original
author and committer timestamps. Connector publication therefore creates new
commit objects. Different metadata, and subsequently different parent commit
identifiers, change the commit SHA even when all tracked files are identical.

For each of the three stages, publication used **the exact original tree
SHA listed above**. Equality of these tree SHAs preserves all file contents,
paths, and executable modes in that snapshot. It does not assert equality of
the commit metadata. [PUBLICATION_MAP.json](PUBLICATION_MAP.json) records the
verified original-to-published commit mapping. A later commit adding
this provenance directory has its own tree and is separate from the three
original analysis snapshots.

## Verification performed when creating this record

Each raw body was read with `git cat-file commit ORIGINAL_SHA`. Its identifier
was checked in two ways:

1. Independently compute SHA-1 over `commit `, the decimal byte length, a NUL
   byte, and the exact raw body.
2. Pass the same body to `git hash-object -t commit --stdin`, without `-w`.

Both calculations reproduce all three original commit SHAs. The saved JSON was
then reopened, its base64 and UTF-8 representations compared byte for byte, and
its Git object hashes checked again. The JSON also records each body's byte
length and SHA-256. No analysis was rerun and no existing report or manifest was
changed to create these records.

## Reconstructing the original local commits

First fetch the published branch or published commit refs identified in the
publication mapping, so that the original trees and their blobs are present in
your repository. Also fetch the base commit if it is not already present. From
the repository root, the following script verifies the saved bytes and writes
the original commit objects in parent order using
`git hash-object -t commit -w --stdin`:

```python
import base64
import hashlib
import json
import subprocess
from pathlib import Path

path = Path("prospective/trait_divergence_depth/provenance/LOCAL_COMMIT_OBJECTS.json")
record = json.loads(path.read_text(encoding="utf-8"))
subprocess.run(
    ["git", "cat-file", "-e", record["base_commit_sha"] + "^{commit}"],
    check=True,
)
for entry in record["entries_in_parent_order"]:
    raw = base64.b64decode(entry["raw_body_base64"], validate=True)
    assert raw == entry["raw_body_utf8"].encode("utf-8")
    assert len(raw) == entry["raw_body_byte_length"]
    assert hashlib.sha256(raw).hexdigest() == entry["raw_body_sha256"]
    object_bytes = b"commit " + str(len(raw)).encode("ascii") + b"\0" + raw
    assert hashlib.sha1(object_bytes).hexdigest() == entry["original_commit_sha"]
    subprocess.run(
        ["git", "cat-file", "-e", entry["tree_sha"] + "^{tree}"],
        check=True,
    )
    for parent in entry["parent_shas"]:
        subprocess.run(["git", "cat-file", "-e", parent + "^{commit}"], check=True)
    recovered = subprocess.check_output(
        ["git", "hash-object", "-t", "commit", "-w", "--stdin"], input=raw
    ).decode("ascii").strip()
    assert recovered == entry["original_commit_sha"]
    print(recovered)
```

This restores commit objects in the local Git object database. It does not
change the working tree, move branch references, publish commits, or rewrite
the connector's published history. A tree object contains file snapshots, not
the original commit metadata; this saved raw-body record supplies that missing
metadata.
