"""Run the local study. PDF verification requires pypdf, Pillow, numpy."""
import argparse
import json
from math import isclose
from pathlib import Path
from fractions import Fraction as F
from core import S,T,FDT,check_ct,margins,tables,require
from ordering import group,mean_proof,relation
from examples import audit
from joint import fixed_distribution

ROOT=Path(__file__).resolve().parent

def agrees(x,y):
    if type(x) is not type(y):return False
    if isinstance(x,float):return isclose(x,y,rel_tol=1e-10,abs_tol=1e-15)
    if isinstance(x,dict):return x.keys()==y.keys() and all(agrees(x[k],y[k]) for k in x)
    if isinstance(x,list):return len(x)==len(y) and all(agrees(a,b) for a,b in zip(x,y))
    return x==y

def compute():
    ct=[[23,i,4-i,7-i,i-2] for i in range(5) if check_ct([23,i,4-i,7-i,i-2])]
    require(len(ct)==3 and len(margins())==9,'Margins')
    data=dict(figure_U=str(S),three_grade_U=str(T),fdg_response_tissue_U=str(FDT),
              grade_table_count=len(margins()),ct_tables=ct,
              order=group(),means=mean_proof(),interaction=relation(),synthetic=audit(),
              fixed_distribution=fixed_distribution())
    return json.loads(json.dumps(data))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pdf',type=Path)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    if args.pdf:tables(args.pdf)
    result=compute()
    checkpoint=ROOT/'results.json'
    if args.write:
        checkpoint.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    require(agrees(json.loads(checkpoint.read_text(encoding='utf8')),result),'Results mismatch')
    print('PASS: complete aggregate comparison.')
    print('Surgical group and FDG response:',result['order']['readouts']['tenths'])
    print('Mean scenario:',result['means']['rows'][5])
    print('Same feature distribution, joint scores:',
          [result['fixed_distribution'][k]['joint'] for k in ('above','below')])
    for mode,item in result['synthetic'].items():
        print('Hypothetical',mode,'total credits versus 390.5',item['above']['total'],item['below']['total'])
