from pathlib import Path
import os, subprocess, sys, tempfile
import pandas as pd
here=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as tmp:
 subprocess.run([sys.executable,str(here/'run.py'),tmp],check=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
 for f in sorted((here/'results').glob('*.csv')):
  pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(Path(tmp)/f.name),atol=1e-6,rtol=1e-6)
  print('PASS',f.name)
