from pathlib import Path
import base64, io, os, hashlib, zipfile
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
out = root/'results'
out.mkdir(exist_ok=True)
source = 'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
paths = [root.parent/source, Path.cwd()/source, root/'input.zip']
if 'BAT_INPUT' in os.environ:
    paths = [Path(os.environ['BAT_INPUT'])]
fp = next((p for p in paths if p.exists()), None)
if fp is None:
    raise FileNotFoundError('Set BAT_INPUT to the v13 frozen_inputs.zip.b64 or its decoded ZIP')
blob = fp.read_bytes()
if fp.name.endswith('.b64'):
    blob = base64.b64decode(blob)
assert hashlib.sha256(blob).hexdigest()=='41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2'
z = zipfile.ZipFile(io.BytesIO(blob))
raw = pd.read_csv(z.open('pair_decisions_v09.csv'))
archive = raw.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>=5").copy()
excluded = ['Pinkaiti','Catuaba','Tolima','PedrasGrandes']
clean = archive[~archive.landscape_id.isin(excluded)].copy()
assert len(archive)==301 and archive.panel_id.nunique()==23 and clean.landscape_id.nunique()==17
assert not archive.duplicated(['taxon_key','panel_id']).any()
assert (archive.lower_count+archive.upper_count == archive.count_total).all()
assert (archive.groupby('panel_id').effort_ratio.nunique()==1).all()
def rate(u,n,r):
    return 100*u/(u+r*(n-u))
