from pathlib import Path
import json,argparse
import numpy as np
from panels import originals,ticks,trace_check,section,sec_summary
from models import needed,rect,horizontal
from uncertainty import pooled,scale

def process(root):
    im,s=originals(root);ax=ticks(im);sec=sec_summary(s)
    audit={str(c):trace_check(im,c) for c in (80,140,200)}
    slices={}
    for t in [185,200,210,340,350,360,390,405]:
        u=section(im,ax,t)
        a,b=[np.asarray(i['center']) for i in u]
        slices[str(t)]=dict(values=u,direct=(b/a[:-1]).tolist(),neighbor=(b-a[1:]).tolist())
    main=slices['350']['values']
    q={str(p):scale(im,ax,main,sec,p) for p in (0,2,4,8)}
    agg={str(p):pooled(im,ax,audit['140']['rows'],p) for p in (0,2,4,5,6,8)}
    return dict(axes=ax,sec=sec,trace=audit,slices=slices,minimum=needed(main,ax),cases=q,pooled=agg)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--inputs',type=Path,default=Path('inputs'))
    ap.add_argument('--out',type=Path,default=Path('results.json'))
    args=ap.parse_args()
    data=process(args.inputs)
    args.out.write_bytes((json.dumps(data,separators=(',',':'),sort_keys=True,allow_nan=False)+'\n').encode())
    print('Saved',args.out)
