"""Independent LP for single-coordinate-per-curve model S, two fixed settings.

Run python -B alt.py in this directory. Input: published workbook only.
Uses openpyxl for the numerical table, and its XML for exact abscissa ties.
Each node has one variable z=s*(fitted-blank), each curve one scale s>=1.
The inequality s>=1 just fixes a lower normalization: the constraints
are homogeneous in s,z and any positive finite set of scales can be
multiplied together by a common factor until all satisfy s>=1.
All results from scipy are floating-point numerical corroboration only.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from collections import Counter
from zipfile import ZipFile
from xml.etree import ElementTree
from hashlib import sha256
import sys,json
sys.path.insert(0,'../../.research-deps')
import openpyxl
import numpy as np
from scipy.optimize import linprog

SOURCE=Path('source/41467_2019_10714_MOESM4_ESM.xlsx')
GROUPS=('D12','T2a','T27','T4','T8','G3a')
labels=tuple(str(i)+s for s in 'BC' for i in (1,2,3))
CAND=tuple((i,j)for i,j in combinations(range(6),2)if i//3==j//3)
CROSS=tuple((i,i+3) for i in range(3))
REFERENCE={'T4':3000,'T8':450,'G3a':7}
def raw():
    assert sha256(SOURCE.read_bytes()).hexdigest()=='3177712db4b81a00a8c1f059ad65bacc52eed569b8fa93c906f5e75f2bce4dfd'
    with ZipFile(SOURCE)as z:
        tab=ElementTree.fromstring(z.read('xl/worksheets/sheet1.xml'))
        raw={c.get('r'):c.findtext('{*}v') for c in tab.findall('.//{*}c')}
    book=openpyxl.load_workbook(SOURCE,read_only=True,data_only=True)
    sheet=book.worksheets[0]
    assert sheet.title=='Figure1 a,b,c,d,e'
    table=list(sheet.values)
    book.close()
    groups={}
    for name,top in zip(GROUPS,(4,17,30,43,56,70)):
        curves=[]
        for tag in labels:
            i=5*(int(tag[0])-1)
            assert name in table[top-1][i]
            j=i+(1 if tag[-1]=='B' else 3)
            rows=[]
            for row in range(top,top+10):
                if table[row][i] is None: break
                x=F(raw[chr(65+i)+str(row+1)])
                assert float(x)==float(table[row][i])
                a,b=map(float,table[row][j:j+2])
                rows.append((x,min(a,b),max(a,b)))
            assert 9<=len(rows)<=10 and rows[0][0]==0
            assert all(z[0]<w[0] for z,w in zip(rows,rows[1:]))
            curves.append(rows)
        groups[name]=curves
    assert sum(len(v)*2 for curves in groups.values() for v in curves)==696
    return groups

def overlapping(a,b,r):
    return min(a[-1][0],b[-1][0]/r)>=2*max(a[1][0],b[1][0]/r)

def shifts(name,curves):
    if name not in REFERENCE:return [F(1)],0
    # Each block's first and last positive abscissae bound r by coverage.
    lower=max([F(1)]+[2*curves[j][1][0]/curves[i][-1][0]for i,j in CROSS])
    upper=min(curves[j][-1][0]/(2*curves[i][1][0])for i,j in CROSS)
    assert lower==1<upper
    breaks=sorted({v[0]/u[0]for i,j in CROSS for u in curves[i][1:] for v in curves[j][1:]
                   if lower<v[0]/u[0]<upper}|{lower,upper})
    # At an exact equality all order inequalities on either neighboring
    # open cell hold, plus the opposite inequality at the tie. Therefore
    # if a tie admits a solution so does an adjacent open cell, including
    # the last cell below the upper coverage bound. Include the published
    # comparison witness as an optional first trial, then all open cells.
    extras=[F(REFERENCE[name])]if lower<F(REFERENCE[name])<=upper else []
    centers=[(a+b)/2 for a,b in zip(breaks,breaks[1:])]
    cand=list(dict.fromkeys(extras+centers))
    assert all(overlapping(curves[i],curves[j],r)for i,j in CROSS for r in cand)
    return cand,len(centers)

def edge(e):
    return labels[e[0]]+':'+labels[e[1]]

def params(rows):
    top=max(v for x,l,v in rows)
    bottom=min(l for x,l,v in rows)
    return (rows[0][1]+rows[0][2])/2,top-bottom
class Program:
    def __init__(self,curves,H,d):
        self.curves=curves
        self.H=H
        self.d=d
        self.beg=np.cumsum([6]+list(map(len,curves)))
        self.n=self.beg[-1]
        self.c=np.r_[np.ones(6),np.zeros(self.n-6)]
        self.base=[]
        self.calls=Counter()
        for i,line in enumerate(curves):
            mean,span=params(line)
            start=self.beg[i]
            self.base.append(self.row((start,1))) # all z>=0 by bounds
            for j,(x,l,u)in enumerate(line[1:],1):
                self.base.extend([
                    self.row((i,l-mean-d*span),(start+j,-1)),
                    self.row((i,mean-u-d*span),(start+j,1)),
                    self.row((start+j-1,1),(start+j,-1))])
        self.control={e:self.join(e,F(1)) for e in CAND}
    def row(self,*terms):
        a=np.zeros(self.n)
        for i,v in terms:a[i]+=v
        return a
    def join(self,e,r):
        a,b=e
        rows=[self.row((a,1),(b,-self.H)),self.row((b,1),(a,-self.H))]
        nodes=sorted([(x,self.beg[a]+j) for j,(x,*_) in enumerate(self.curves[a])]
                    +[(x/r,self.beg[b]+j)for j,(x,*_) in enumerate(self.curves[b])])
        for (x,p),(y,q) in zip(nodes,nodes[1:]):
            rows.append(self.row((p,1),(q,-1)))
            if x==y:rows.append(self.row((p,-1),(q,1)))
        return rows
    def solve(self,ctrl,cross,stage):
        a=np.asarray(self.base+[row for e in ctrl for row in self.control[e]]+cross)
        obj=linprog(self.c,A_ub=a,b_ub=np.zeros(len(a)),
                    bounds=[(1,None)]*6+[(0,None)]*(self.n-6),method='highs-ds',
                    options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        assert obj.status in (0,2),obj.message
        self.calls[stage+('_ok'if obj.success else '_infeasible')]+=1
        return obj.x if obj.success else None
    def validate(self,v,ctrl,r):
        # Re-express z in original units and check every pair of ordered
        # input positions, not only the consecutive inequalities in the LP.
        curves=self.curves
        error=[0.]
        fits={}
        for i,raw in enumerate(curves):
            zero,span=params(raw)
            fitted=v[self.beg[i]:self.beg[i+1]]/v[i]+zero
            error.extend([abs(fitted[0]-zero),max(-np.diff(fitted)),1-v[i]])
            for q,(x,l,u) in zip(fitted,raw):
                error.extend([l-self.d*span-q,q-u-self.d*span])
            fits[labels[i]]=list(fitted)
        gains={}
        for a,b in tuple(ctrl)+CROSS:
            ratio=r if (a,b)in CROSS else F(1)
            assert overlapping(curves[a],curves[b],ratio)
            first=fits[labels[a]];second=fits[labels[b]]
            beta=v[b]/v[a];alpha=first[0]-beta*second[0]
            gains[edge((a,b))]=[alpha,beta]
            error.extend([1/self.H-beta,beta-self.H])
            for i,(x,*_)in enumerate(curves[a]):
                for j,(y,*_)in enumerate(curves[b]):
                    dif=first[i]-(alpha+beta*second[j])
                    if x*ratio<=y:error.append(dif)
                    if x*ratio>=y:error.append(-dif)
        assert max(error)<1e-8,max(error)
        return dict(max_violation=max(error),scales=dict(zip(labels,v[:6])),fits=fits,
                    pair_shift_scale=gains)
    def nonright(self):
        # If r<=1, the mapped second curve at x must reach or exceed
        # the first curve there, and the zero-dose values must agree.
        # Use only the 0 and one positive position, even with free blanks.
        proofs=[]
        for i,j in CROSS:
            left,right=[self.curves[l] for l in (i,j)]
            sa,sb=params(left)[1],params(right)[1]
            for q,((x,l,_),(y,_,u)) in enumerate(zip(left[1:],right[1:]),1):
                assert x==y
                L=l-left[0][2]-2*self.d*sa
                R=u-right[0][1]+2*self.d*sb
                gap=L-max(self.H*R,R/self.H)
                proofs.append((gap,edge((i,j)),q))
        gap,pair,q=max(proofs)
        assert gap>1e-8,gap
        return dict(positive_gap=gap,edge=pair,positive_position_index=q)
def maximize(name,curves,H,d):
    p=Program(curves,H,d)
    cand,cells=shifts(name,curves)
    ban_nonright=p.nonright() if name in REFERENCE else None
    singles=[e for e in CAND if overlapping(curves[e[0]],curves[e[1]],F(1))
             and p.solve([e],[],'single') is not None]
    valid=[]
    for r in cand:
        cross=[t for e in CROSS for t in p.join(e,r)]
        if p.solve([],cross,'foreign')is not None:
            valid.append((r,cross))
    info=dict(open_cells=cells,tested=len(cand),cross_feasible=len(valid),
              nonright_exclusion=ban_nonright,controls_not_ruled_out_alone=list(map(edge,singles)))
    for count in range(len(singles),-1,-1):
        for ctrl in combinations(singles,count):
            if p.solve(ctrl,[],'combined_controls')is None:continue
            for r,cross in valid:
                v=p.solve(ctrl,cross,'joint')
                if v is None:continue
                witness=p.validate(v,ctrl,r)
                return dict(**info,maximum=count,selected=list(map(edge,ctrl)),r=str(r),
                            count_by_stage=dict(p.calls),**witness)
    return dict(**info,maximum=None,count_by_stage=dict(p.calls))

def main():
    assert __debug__
    out={}
    data=raw()
    for H,d in [(2.5,.17),(2.,.21)]:
        res={}
        for k,curves in data.items():
            q=maximize(k,curves,H,d)
            print(H,d,k,q['maximum'],q.get('r'),q.get('selected'),q.get('max_violation'),flush=True)
            res[k]=q
        total=sum(q['maximum'] for q in res.values()) if all(q['maximum']is not None for q in res.values())else None
        out[str(H)]=dict(H=H,d=d,total=total,groups=res)
        print('total',total,flush=True)
    Path('alt.json').write_bytes((json.dumps(out,indent=1)+'\n').encode())
if __name__=='__main__':main()
