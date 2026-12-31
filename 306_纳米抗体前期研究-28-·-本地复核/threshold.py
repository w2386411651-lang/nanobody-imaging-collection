"""T8, fixed five controls: exact r profile including endpoints and W2=0.

Run python -B threshold.py from this directory. Uses graph.graph's order
closure and an adaptation of graph.s_solve to append an equality constraint.
The pre-existing signal and dose intervals are never rounded.
"""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import json
from graph import BASE, V, graph, bounds, grids, s_solve
from witness import ctrl_ok

K='T8'
CONTROLS=['1B:2B','1B:3B','2B:3B','1C:2C','1C:3C']
EDGES=BASE+CONTROLS
PAIRS=[tuple(tag.split(':')) for tag in BASE]
Z,O=F(0),F(1)
SETTINGS=[(F('2.5'),F('.17')),(F('2.2996'),F('.188921'))]


def partition():
    # All horizontal order changes are within the three paired blocks.
    # Each B/C grid is identical within a block. The overlap cap therefore
    # depends only on the first positive B and the last C concentration.
    x=grids(K)
    rows=bounds(K,Z)
    sources=defaultdict(list)
    cap=min(x[c][-1]/(2*x[b][1]) for b,c in PAIRS)
    assert cap>1
    for b,c in PAIRS:
        assert x[b]==x[c] and x[b][0]==0
        for i,p in enumerate(x[b][1:],1):
            for j,q in enumerate(x[c][1:],1):
                if O<q/p<=cap:
                    sources[q/p].append([b,rows[b][i][3],c,rows[c][j][3],'xC/xB'])
        if x[c][-1]==2*cap*x[b][1]:
            sources[cap].append([b,rows[b][1][3],c,rows[c][-1][3],'xC/(2*xB)'])
    assert max(sources)==cap
    cuts=[O]+sorted(sources)
    return cuts,sources


def solve(d,h,r,flat):
    rows=bounds(K,d)
    ids,pred=graph(K,r,EDGES)
    left=ids.index(('2B',1))
    right=ids.index(('2C',len(rows['2C'])-1))
    assert pred[right]&(1<<left)
    if flat:
        # For an already transitively closed graph, adding right <= left
        # propagates all predecessors of right to every successor of left.
        # A path using the new edge twice can be shortened to use it once.
        before=pred[right]
        pred=[mask|before if mask&(1<<left) else mask for mask in pred]
        assert pred[left]==pred[right]

    # For each implied order node i <= node j, require
    # low[i] * scale[i] <= high[j] * scale[j]. Conversely these inequalities
    # suffice by taking the running maximum of all scaled predecessor lows.
    n=len(V)
    m=[[Z]*n for s in V]
    for tag in EDGES:
        i,j=[V.index(a) for a in tag.split(':')]
        m[i][j]=m[j][i]=h
    labels=[V.index(a) for a,i in ids]
    low=[max(Z,rows[a][i][1]) for a,i in ids]
    high=[rows[a][i][2] for a,i in ids]
    for j,mask in enumerate(pred):
        if high[j]<0:
            return None
        while mask:
            i=mask.bit_length()-1
            mask^=1<<i
            if low[i]>0:
                if high[j]==0:
                    return None
                s,t=labels[i],labels[j]
                m[s][t]=max(m[s][t],low[i]/high[j])

    # No improving cycle iff the greatest path products stabilize after
    # paths of length at most n-1, with all starting scales equal to 1.
    w=[O]*n
    for _ in range(n):
        updated=[max(w[j],max(w[i]*m[i][j] for i in range(n))) for j in range(n)]
        if w==updated:
            break
        w=updated
    else:
        return None
    vals={s:[] for s in V}
    for j,(s,k) in enumerate(ids):
        z=max(low[i]*w[labels[i]] for i in range(len(ids)) if pred[j]&(1<<i))
        assert low[j]*w[labels[j]]<=z<=high[j]*w[labels[j]]
        vals[s].append(z)
    for tag in EDGES:
        a,b=tag.split(':')
        q=r if tag in BASE else O
        assert h<=w[V.index(b)]/w[V.index(a)]<=1/h
        x=grids(K)
        assert min(x[a][-1],x[b][-1]/q)>=2*max(x[a][1],x[b][1]/q)
        # Check all original orders directly, including both sides of a tie.
        pts=list(zip(x[a],vals[a]))+[(u/q,v) for u,v in zip(x[b],vals[b])]
        assert all(s>t or y<=z for s,y in pts for t,z in pts)
    assert not flat or vals['2B'][1]==vals['2C'][-1]
    return w

def components(cuts,mask):
    # mask[2*i] describes (cuts[i],cuts[i+1]); mask[2*i+1] is cuts[i+1].
    out=[]
    for i,v in enumerate(mask):
        if not v:
            continue
        if i==0 or not mask[i-1]:
            left=cuts[(i+1)//2]
            op='[' if i%2 else '('
        if i+1==len(mask) or not mask[i+1]:
            right=cuts[1+i//2]
            close=']' if i%2 else ')'
            out.append(dict(lo=str(left),hi=str(right),interval=f'{op}{left},{right}{close}'))
    return out


def main():
    assert __debug__
    cuts,sources=partition()
    out={'group':K,'controls':CONTROLS,'cuts':list(map(str,cuts)),
         'mask_order':'For successive a,b in cuts: (a,b) then {b}. r=1 excluded.',
         'source_key':'[first curve, workbook row, second curve, workbook row, formula]',
         'flat_nodes':[['2B',bounds(K,Z)['2B'][1][3]],['2C',bounds(K,Z)['2C'][-1][3]]],
         'settings':[]}
    used={cuts[-1]}
    for H,d in SETTINGS:
        assert ctrl_ok(K,d,H)==CONTROLS
        mask=[[],[]]
        for a,b in zip(cuts,cuts[1:]):
            for r in ((a+b)/2,b):
                for i in range(2):
                    mask[i].append(solve(d,1/H,r,bool(i)) is not None)
                assert mask[0][-1]==bool(s_solve(K,d,1/H,r,EDGES))
                assert mask[0][-1] or not mask[1][-1]
        obj={'H':str(H),'d':str(d)}
        for name,bits in zip(('feasible','zero_W2'),mask):
            spans=components(cuts,bits)
            obj[name]={'intervals':spans,'mask':''.join('1' if bit else '0' for bit in bits)}
            used.update(F(span[k]) for span in spans for k in ('lo','hi'))
            print(H,d,name,[(s['interval'],float(F(s['lo'])),float(F(s['hi']))) for s in spans])
        out['settings'].append(obj)
    out['endpoint_sources']={str(q):sources[q] for q in sorted(used) if q>1}
    print(len(cuts)-1,'open intervals and as many individual endpoints per setting')
    print(out['endpoint_sources'])
    Path('threshold.json').write_bytes((json.dumps(out,indent=1)+'\n').encode())


if __name__=='__main__':
    main()
