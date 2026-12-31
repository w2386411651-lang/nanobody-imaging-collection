from pair import run,get
import sys
from pathlib import Path
if __name__=='__main__':
 run(get('external'))
 for f in ["matrices.json"]:
  Path('external_'+f).write_bytes(Path(f).read_bytes())
 run(get('panels'))
