from pathlib import Path
import argparse,hashlib,json
from optical import get_image,axes,verticals,sixth,Trace
from compare import analyze,levels
from order import joint,brackets
from convex import assess
from certificate import certify
import numpy as np
def main(inputs):
    name='og14.pdf'
    src=json.loads(Path('sources.json').read_text())[name]
    p=inputs/name
    if hashlib.sha256(p.read_bytes()).hexdigest()!=src[1]:
        raise ValueError('Wrong source file')
    g=get_image(p)
    ax=axes(g)
    m=analyze(g,ax)
    b,c=[Trace(g,ax,k) for k in ('B','C')]
    assert abs(b.axis['y'][1]-c.axis['y'][1])<1e-10
    times=[150,200,250,300,350]
    rows={t:joint(b,c,levels,m['E'],t) for t in times}
    def combine(keys,any_merge=False):
        return brackets({t:rows[t] for t in keys},levels,abs(b.axis['y'][1]),any_merge)
    summary={'top':combine(times),'any':combine(times,True),
             'only300':combine([300]),'only350':combine([350]),
             'omit300':combine([150,200,250,350],True)}
    f=sixth(g,ax)
    f['E_center']=m['E'][5]
    f['sensitivity']={}
    for k in (2,4):
        def pert(v,panel):
            u=2*k/abs(ax[panel]['y'][1])
            return [v-u,v+u]
        f['sensitivity'][str(k)]={'E':pert(f['E_center'],'E'),
                                  'F':pert(f['triangle_marker_center'],'F')}
    return dict(source=src,axes=ax,marks=verticals(g),comparison=m,rank_rows=rows,
                rankings=summary,sixth=f,shape=assess(rows,levels,m['E'],b,c),
                certificates=certify(rows,levels,m['E'],abs(b.axis['y'][1])))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--inputs',type=Path,default=Path('inputs'))
    ap.add_argument('--out',type=Path,default=Path('results.json'))
    args=ap.parse_args()
    data=main(args.inputs)
    args.out.write_bytes((json.dumps(data,allow_nan=False,sort_keys=True,separators=(',',':'))+'\n').encode())
    print('Saved',args.out,'best graphical match',data['comparison']['best'])
