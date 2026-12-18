import tempfile,subprocess,sys,os
from pathlib import Path
import pandas as pd
here=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as tmp:
 subprocess.run([sys.executable,str(here/'run.py'),tmp],env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),check=True)
 for f in sorted((here/'results').glob('*.csv')):
  left=pd.read_csv(f)
  pd.testing.assert_frame_equal(left,pd.read_csv(Path(tmp)/f.name),atol=1e-6,rtol=1e-6,check_exact=False)
  print('PASS',f.name,len(left))
