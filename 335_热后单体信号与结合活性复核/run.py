"""Rebuild aggregate readouts from the pinned university copy."""
from pathlib import Path
import argparse,json,hashlib
from measure import images,binding4,mono4
from calibration import compatible,thermal10,common
from shape import check

def analyze(d):
    src=json.loads(Path(__file__).with_name('sources.json').read_bytes())
    for n,(url,sha) in src.items():
        if hashlib.sha256((d/n).read_bytes()).hexdigest()!=sha:
            raise ValueError('unexpected PDF version')
    g,m=images(d/'og14.pdf')
    b=binding4(g)
    a=mono4(g,b)
    t=thermal10(m)
    s=check(m)
    for p in ('2','4','8'):
        for key in ('peak','window'):
            box=[(x,y) for x,(_,y) in zip(s[p][key],t['cases'][p]['bounds'])]
            s[p][key+'_test']={
                'min_differences':[y[0]-x[1] for x,y in box],
                'gain_required':common(box),
                'possible':{k:compatible(box,k) for k in ('same','gain','affine','anchored','square')}}
    return {'binding4':b,'monomer4':a,'bars10':t,'shape10':s}

def main():
    if not __debug__:raise SystemExit('Do not disable assertions.')
    ap=argparse.ArgumentParser()
    ap.add_argument('--inputs',type=Path,default=Path('inputs'))
    ap.add_argument('--out',type=Path,default=Path('results.json'))
    args=ap.parse_args()
    args.out.write_bytes((json.dumps(analyze(args.inputs),indent=2,allow_nan=False)+'\n').encode('utf-8'))
    print('Rebuilt',args.out)

if __name__=='__main__':main()
