"""Restore the immutable GBIF record archive used for protocol matching."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys


HERE=Path(__file__).resolve().parent
spec=spec_from_file_location("restore_gbif",HERE.parents[1]/"north/input/prepare.py")
restore=module_from_spec(spec)
spec.loader.exec_module(restore)
archive={"directory":"raw","artifact_id":15011316511,"size_bytes":8313173,
         "sha256":"9cbf03a3a72916ad4fd1195fadc920a92dfbf930ef6238893f76957754ac44b5"}


if __name__=="__main__":
    restore.stage_artifact(HERE,archive,"https://api.github.com/repos/zuizui0223/batter",
                           "--verify-only" in sys.argv)
    print("Verified original record archive and extracted files.")
