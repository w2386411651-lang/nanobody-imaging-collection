"""Rebuild all summaries locally. No network or identifying output."""
from pathlib import Path
from argparse import ArgumentParser
import json,sys
from fractions import Fraction
from source import read,paper,series,PET,six,scale
from readers import study,clinical
from ranks import score,same_count,envelope,require
from matched import joined

ROOT=Path(__file__).resolve().parent

def compute(path):
    data=read(path)
    a,b=[series(data,'6E',t)for t in PET]
    d=dict(accuracy=clinical(data),readers=study(data),scales=scale(data),figure6=six(data),
           original=[score(a),score(b)],matched_38=same_count(a,b),unrestricted=envelope(a,b))
    print('Baseline checks passed. Solving matched subsets...',flush=True)
    d['matched']=joined(a,b)
    return json.loads(json.dumps(d,default=str))

if __name__=='__main__':
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--inputs',type=Path,default=ROOT/'inputs')
    ap.add_argument('--pdf',action='store_true')
    ap.add_argument('--write',action='store_true')
    args=ap.parse_args()
    if args.pdf:paper(args.inputs)
    d=compute(args.inputs/'pfbc.xlsx')
    out=ROOT/'results.json'
    if args.write:out.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    require(json.loads(out.read_text(encoding='utf8'))==d,'Aggregate output mismatch')
    print('Matched sizes and minimum net concordant pairs:',[(r['n'],r['worst_gap_pairs']) for r in d['matched']])
    print('Reader split difference at whole femur and head:',[d['readers']['rows'][k]['gap40']for k in ['Femur','Femoral_head']])
    print('PASS: all primary summaries.')
