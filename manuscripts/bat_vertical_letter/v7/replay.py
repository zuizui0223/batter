"""Reproduce revision 7 supplementary analyses without writing in the checkout."""
import base64, hashlib, io, os, shutil, subprocess, sys, tempfile, zipfile
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
source = root.parents[2] / 'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
blob = base64.b64decode(source.read_bytes())
if hashlib.sha256(blob).hexdigest() != '41092c1894087935411b2d6e588acee608687cc80ae92c0ee10358c5f3938bd2':
    raise ValueError('Unexpected v13 frozen input')
with tempfile.TemporaryDirectory() as temp:
    p = Path(temp)
    for folder in ('sound','bw'):
        shutil.copytree(root/folder, p/folder)
    shutil.copy(root/'uncertainty.py', p)
    for name in ('observations.csv','phylogeny.npz'):
        shutil.copy(p/'sound'/name,p/'bw')
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        for name in ('BatVerticalDB_v0.9_design.sqlite','pair_decisions_v09.csv'):
            (p/'bw'/name).write_bytes(z.read(name))
    for script in ('sound/run.py','sound/detail.py','uncertainty.py','bw/audit.py'):
        path=p/script
        subprocess.run([sys.executable,str(path)],cwd=path.parent,check=True,
                       env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
    for result in ('sound/detail.csv','paired.csv','bw/matched.csv','bw/scores.csv'):
        a=pd.read_csv(p/result)
        b=pd.read_csv(root/'expected'/Path(result).name)
        pd.testing.assert_frame_equal(a,b,check_exact=False,rtol=1e-7,atol=1e-8)
        print('PASS',result,len(a),'rows')
    print('PASS supplementary analyses S12 and S13')
