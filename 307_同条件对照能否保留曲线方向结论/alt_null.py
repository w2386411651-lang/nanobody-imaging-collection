"""Numerical cross-check of all bounded-gain no-shift thresholds, pinned blank.

Use python -B alt_null.py in this directory (openpyxl and scipy required).
Input: three published XLSX workbooks. Output: pair ID -> widening d,
as fractions of raw spans, not percentages. No derived input tables.
"""
from collections import defaultdict
from itertools import combinations
import json
from math import isfinite
from pathlib import Path
from statistics import fmean
import sys
sys.path.insert(0, '../../.research-deps')
from openpyxl import load_workbook
from scipy.optimize import linprog


def get_sheets(name, titles):
    book=load_workbook(Path('source')/name, data_only=True, read_only=True)
    try:
        return [list(book[title].values) for title in titles]
    finally:
        book.close()


def read_curves():
    groups=defaultdict(dict)
    [cf]=get_sheets('41467_2019_10714_MOESM4_ESM.xlsx',['Figure1 a,b,c,d,e'])
    for i,header in enumerate(cf):
        if not str(header[0]).startswith('['):
            continue
        label=header[0].split(']')[0][1:]
        for j in (0,5,10):
            block=int(cf[i-1][j+1].removeprefix('Data'))
            assert header[j]==header[0]
            for mode,offset in [('B',1),('C',3)]:
                assert ('F508del' in header[j+offset])==(mode=='C')
                assert header[j+offset]==header[j+offset+1]
                ys={}
                for row in cf[i+1:]:
                    if row[j] is None:
                        break
                    assert row[j] not in ys
                    ys[row[j]]=row[j+offset:j+offset+2]
                assert len(ys) in (9,10)
                groups['A_'+label][str(block)+mode]=ys

    [s11]=get_sheets('42003_2025_9166_MOESM3_ESM.xlsx',['Figure S11'])
    for k,start,exp in [('X',0,3),('Y',14,4)]:
        assert s11[start][0]==('Figure S11-A' if k=='X' else 'Figure S11-B')
        n=0
        for col,name in enumerate(s11[start+2][1:],1):
            if not name:
                continue
            n+=1
            label=name.split()[0].removeprefix('VUN')
            assert label in ('400','700')
            mode='C' if '+ GD 301' in name else 'B'
            block=int(s11[start+1][1+12*((col-1)//12)].split()[1])
            ys={}
            for row in s11[start+3:]:
                if row[0] is None:
                    break
                assert row[0] not in ys
                ys[row[0]]=row[col:col+3]
            assert len(ys)==8
            groups[k+'_'+label][str(block)+mode]=ys
        assert n==4*exp

    titles=['SFig 2A','SFig 2B','SFig 2C','SFig 2D','SFig E','SFig 2F','SFig 2G ','SFig 2H']
    images=get_sheets('Zenodo14945366_S2.xlsx',titles)
    for label,table in zip('ABCDEFGH',images):
        assert table[0][3:]==('AF488_detections','Coincident_detections')
        by_rep=defaultdict(lambda:defaultdict(list))
        for x,rep,_,den,num in table[1:]:
            assert rep in ('1','2','3') and den>0 and num is not None
            by_rep[rep][x].append(num/den)
        assert len(by_rep)==3
        for rep,c in by_rep.items():
            groups['Z_'+label][rep+'B']={x:(fmean(ys),) for x,ys in c.items()}
    assert len(groups)==18
    return groups


def center(raw):
    assert min(raw)==0 and len(raw)>=6
    vals=[v for row in raw.values() for v in row]
    assert all(isfinite(v) for v in vals)
    span=max(vals)-min(vals)
    assert span>0
    zero=fmean(raw[0])
    points=[(x,(min(raw[x])-zero)/span,(max(raw[x])-zero)/span)
            for x in sorted(raw) if x>0]
    # The blank has no widening. Every positive interval must reach >=0.
    floor=max([0.]+[-hi for x,lo,hi in points]+[
        (lo-hi)/2 for x,lo,_ in points for y,_,hi in points if x<y])
    return span,points,floor


def threshold(left,right):
    # LP variables s,t,d: weights s+t=1 multiply independently normalized
    # centered signals. Raw right-to-left gain beta=t*D_left/(s*D_right).
    # For any two ordered positive nodes from different curves, require
    # their lower/upper endpoints to be ordered. Width terms sum to d.
    p,a,fa=center(left)
    q,b,fb=center(right)
    rows=[]
    for x,l,h in a:
        for y,u,v in b:
            if x<=y:
                rows.append([l,-v,-1])
            if y<=x:
                rows.append([-h,u,-1])
    fit=linprog([0,0,1],A_ub=rows,b_ub=[0]*len(rows),
                A_eq=[[1,1,0]],b_eq=[1],
                bounds=[(p/(p+2*q),p/(p+.5*q)),(0,1),(max(fa,fb),None)],
                method='highs-ds',options={'primal_feasibility_tolerance':1e-10,
                                          'dual_feasibility_tolerance':1e-10})
    assert fit.success,fit.message
    s,t,d=map(float,fit.x)
    gain=t*p/(s*q)
    assert .5-1e-8<=gain<=2+1e-8
    # Recheck the primal solution in original blank-centered signal units
    # with one common response value at each x, including exact ties.
    fitted=0.
    for x in sorted(set(left)|set(right)):
        if x==0:
            continue
        intervals=[]
        for curve,w,g in [(left,p,1.),(right,q,gain)]:
            if x in curve:
                zero=fmean(curve[0])
                width=(d+1e-8)*w
                intervals.append((g*(min(curve[x])-zero-width),
                                  g*(max(curve[x])-zero+width)))
        fitted=max([fitted]+[l for l,h in intervals])
        assert fitted<=min(h for l,h in intervals)
    return d


def main():
    assert __debug__
    out={}
    for group,curves in sorted(read_curves().items()):
        names=sorted(curves,key=lambda s:(s[-1],int(s[:-1])))
        ds={a+':'+b:threshold(curves[a],curves[b]) for a,b in combinations(names,2)}
        assert len(ds)=={'A':15,'X':15,'Y':28,'Z':3}[group[0]]
        print(group,len(ds),min(ds.values()),max(ds.values()))
        out.update({group+'/'+key:d for key,d in ds.items()})
    assert len(out)==200
    Path('alt_null.json').write_bytes((json.dumps(out,indent=1)+'\n').encode())


if __name__=='__main__':
    main()
