"""Run the offline checks, with standard-library Python 3.11 or newer."""
import subprocess, sys
from pathlib import Path
if __name__=='__main__':
    if not __debug__ or sys.version_info<(3,11):
        raise RuntimeError('Run with Python 3.11+ without -O')
    root=Path(__file__).resolve().parent
    for name in 'study comparison interval independent missing context_shift cross_context rounding sharing footrule verify'.split():
        print('Checking',name,flush=True)
        subprocess.run([sys.executable,'-E','-B','-S',name+'.py'],check=True,cwd=root)
