"""Offline reproduction. Python 3.12+ with requirements.txt installed."""
import os
import sys
import subprocess
from pathlib import Path
HERE=Path(__file__).resolve().parent
for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[name]='1'
for script in ['validate','uncertainty','coefficients','dynamics','ccd_check','export_track','verify_outputs']:
    print('Running',script,flush=True)
    subprocess.run([sys.executable,'-B',str(HERE/(script+'.py'))],cwd=HERE,check=True)
print('All offline checks completed.')
