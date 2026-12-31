"""Run the offline checks, with standard-library Python 3.11 or newer."""
import subprocess, sys
from pathlib import Path
if __name__=='__main__':
    if not __debug__ or sys.version_info<(3,11):
        raise RuntimeError('Run with Python 3.11+ without -O')
    root=Path(__file__).resolve().parent
    for name in 'statistics76 real_check pore/reproduce verify'.split():
        if name=='verify'and (root/'source/events_A.npz').exists():
            subprocess.run([sys.executable,'-E','-B','-S','check_positions.py'],check=True,cwd=root)
        print('Checking',name,flush=True)
        subprocess.run([sys.executable,'-E','-B','-S',name+'.py'],check=True,cwd=root)
