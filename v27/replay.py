"""Run from any directory after extraction. No network access is required with a local input."""
import os,sys,subprocess
from pathlib import Path
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',MPLBACKEND='Agg')
root=Path(__file__).resolve().parent
if len(sys.argv)>1:
    os.environ['BAT_INPUT']=str(Path(sys.argv[1]).resolve())
from common import fp
for job in ['repeats','season_exact','direction','third','expected/expected','verify','figure']:
    print('Running',job,flush=True)
    args=[sys.executable,str(root/(job+'.py'))]
    if job.startswith('expected'):args.append(str(fp.resolve()))
    subprocess.run(args,check=True,cwd=root)
