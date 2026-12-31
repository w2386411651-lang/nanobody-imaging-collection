from pathlib import Path
import argparse,json
from evidence import compute
parser=argparse.ArgumentParser()
parser.add_argument('--inputs',type=Path,default=Path('inputs'))
parser.add_argument('--out',type=Path,default=Path('results.json'))
args=parser.parse_args()
if not __debug__:raise SystemExit('Run without -O to enable assertions.')
r=compute(args.inputs)
args.out.write_bytes((json.dumps(r,indent=2,ensure_ascii=False)+'\n').encode('utf8'))
print('Rebuilt',args.out)
