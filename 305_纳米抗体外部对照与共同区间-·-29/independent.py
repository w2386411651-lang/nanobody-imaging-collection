"""Independent LP audit of aggregate direct measurements only, Dec 2026.

Read XLSX via openpyxl; retain worksheet XML decimals for horizontal coordinates.
Represent each node in common units divided by max(D1,beta*D2), so that the
two spans s1,s2 have max 1. Either s1=1 or s2=1. In each case all constraints
and W are linear. For free-baseline feasibility one can always take s1=1
without imposing any limit on s2. A free offset is then allowed on side 2.
"""
from pathlib import Path
from fractions import Fraction as F
from zipfile import ZipFile
from xml.etree import ElementTree as ET
from itertools import combinations
from collections import Counter
from hashlib import sha256
import sys,json
sys.path.insert(0,'../../.research-deps')
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter as col
import numpy as np
from scipy.optimize import linprog

FILES={
 '52947':('41467_2024_52947_MOESM6_ESM.xlsx','17ab0bc2e9cf300b96bfed899819889ef25bd03420b60cca3547f3e6fd1a8666'),
 '72093':('41467_2026_72093_MOESM10_ESM.xlsx','84a001539205958380acb303de6560e4cf895afa395e9ab8a7ef4e7e0f9523df')
}
SETTINGS=[(2.5,.17),(2.,.21)]
NAMES=['Fig 1b']+['Sup Figure 5'+k for k in 'ABCDeFGH']

def read():
    for src,(filename,digest) in FILES.items():
        path=Path('source')/filename
        assert sha256(path.read_bytes()).hexdigest()==digest
        wb=load_workbook(path,read_only=True,data_only=True)
        with ZipFile(path) as fil:
            for no in ([1] if src=='52947' else range(30,38)):
                tab=wb.worksheets[no-1]
                assert tab.title==NAMES[0 if no==1 else no-29]
                root=ET.fromstring(fil.read('xl/worksheets/sheet%d.xml'%no))
                acells={a.get('r'):a.findtext('{*}v')for a in root.findall('.//{*}c')
                        if a.get('r').startswith('A')}
                data=[(j,row) for j,row in enumerate(tab.values,1)if type(row[0]) in (float,int)]
                lo,hi=(4,9)if no==1 else (3,8)if no in [32,33]else (2,7)if no<34 else (2,13)
                assert [j for j,_ in data]==list(range(lo,hi+1))
                x=[F(acells['A'+str(j)])for j,row in data]
                assert x==sorted(set(x)) and x[0]==0 and all(float(t)==row[0] for t,(j,row)in zip(x,data))
                n,w=(5,3) if no==1 else (2,2)
                groups={}
                absent=[]
                for q in range(n):
                    l=1+q*w
                    ys=[]
                    for j,row in data:
                        values=[]
                        for k in range(l,l+w):
                            if (no,j,k)==(37,4,3):
                                assert row[k]=='18825.7*' # source explicitly flags D4 only
                                absent.append(col(k+1)+str(j))
                            else:
                                assert type(row[k])in (float,int)
                                values.append(float(row[k]))
                        assert len(values)>=1
                        ys.append(values)
                    groups[col(l+1)+':'+col(l+w)]=ys
                assert len(absent)==int(no==37)
                print(tab.title,'positions',len(x),'absent',absent,flush=True)
                yield src,tab.title,x,groups,dict(rows=[lo,hi],missing=absent,total=sum(len(v)for ys in groups.values()for v in ys))
        wb.close()

def profile(x):
    left=2*x[1]/x[-1];right=x[-1]/(2*x[1])
    assert 0<left<1<right
    cuts=sorted({a/b for a in x[1:]for b in x[1:]if left<=a/b<=right}|{left,right})
    check=[]
    for i,t in enumerate(cuts):
        if i:check.append((cuts[i-1]+t)/2)
        check.append(t)
    assert all(min(x[-1],x[-1]/q)>=2*max(x[1],x[1]/q)for q in check)
    return dict(cuts=list(map(str,cuts)),representatives=list(map(str,check)))

def stats(y):
    span=max(map(max,y))-min(map(min,y))
    assert span>0
    blank=sum(y[0])/len(y[0])
    return span,blank,[((min(v)-blank)/span,(max(v)-blank)/span)for v in y]

def category(mask,reps):
    left=any(ok and r<1 for ok,r in zip(mask,reps))
    right=any(ok and r>1 for ok,r in zip(mask,reps))
    same=bool(mask[reps.index(1)])
    word='null' if same else 'both_excluding_null' if left and right else 'left' if left else 'right' if right else 'infeasible'
    return dict(mask=''.join('1'if ok else '0'for ok in mask),left=left,same=same,right=right,category=word)

class LP:
    def __init__(self,x,y1,y2,H,d):
        self.x=x
        self.H=H
        self.d=d
        self.y=(y1,y2)
        self.n=n=len(x)
        self.N=3+2*n # spans in common units, free offset, and scaled nodes
        self.eye=np.eye(self.N)
        self.errors=[]
        self.calls=Counter()
        self.stats=[stats(u)for u in self.y]
        self.rowsets={}
        for pin in (True,False):
            M=[]
            d1,d2=[u[0]for u in self.stats]
            M.extend([self.eye[1]-self.eye[0]*(d2*H/d1),self.eye[0]*(d2/(d1*H))-self.eye[1]])
            for j,(D,zero,range_y)in enumerate(self.stats):
                for i,(low,high)in enumerate(range_y):
                    lower=low-d;upper=high+d
                    if pin and i==0:lower=upper=0.
                    node=self.eye[3+j*n+i]-j*self.eye[2]
                    M.extend([lower*self.eye[j]-node,node-upper*self.eye[j]])
            self.rowsets[pin]=M
    def merge(self,r):
        points=sorted([(t,3+i)for i,t in enumerate(self.x)]+[(t/r,3+i+self.n)for i,t in enumerate(self.x)])
        orders=[]
        for (x,i),(y,j) in zip(points,points[1:]):
            orders.append(self.eye[i]-self.eye[j])
            if x==y:orders.append(self.eye[j]-self.eye[i])
        lo=max(self.x[1],self.x[1]/r);hi=min(self.x[-1],self.x[-1]/r)
        assert 2*lo<=hi
        first=next(i for t,i in points if t==lo)
        last=next(i for t,i in points if t==hi)
        self.sorting=orders
        self.r=r
        self.gain=self.eye[last]-self.eye[first]
        self.points=points
    def optimize(self,mode,anchor=0):
        pin=mode!='free'
        M=np.vstack(self.rowsets[pin]+self.sorting+([self.gain]if mode=='flat' else []))
        objective=self.gain if mode=='min' else -self.gain if mode=='max' else self.gain*0.
        bounds=[(0,1 if pin else None)]*2+[(0,0) if pin else (None,None)]+[(None,None)]*(2*self.n)
        bounds[anchor]=(1,1)
        res=linprog(objective,A_ub=M,b_ub=np.zeros(len(M)),bounds=bounds,method='highs-ds',
                    options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
        assert res.status in (0,2),res.message
        self.calls[mode]+=1
        if res.status==2:return None
        z=res.x
        beta=z[1]*self.stats[0][0]/(z[0]*self.stats[1][0])
        assert z[0]>0 and z[1]>0
        errs=[beta-self.H,1/self.H-beta,abs(z[anchor]-1)]
        if pin:errs.extend([abs(max(z[:2])-1),abs(z[2])])
        for j,(span,blank,intervals) in enumerate(self.stats):
            for i,(l,u) in enumerate(intervals):
                fit=(z[3+j*self.n+i]-j*z[2])/z[j]
                errs.extend([l-self.d-fit,fit-u-self.d])
                if pin and not i:errs.append(abs(fit))
        errs.extend(z[i]-z[j]for x,i in self.points for y,j in self.points if x<=y)
        w=self.gain@z
        if mode=='flat':errs.append(abs(w))
        err=float(max(errs))
        assert err<1e-8
        self.errors.append(err)
        return dict(r=str(self.r),beta=float(beta),scaled_fit=z[3:].tolist(),spans=z[:2].tolist(),W=float(w)if pin else None)
    def trace(self,reps):
        free=[];pin=[];flat=[];minima=[];maxima=[]
        for r in reps:
            self.merge(r)
            free.append(self.optimize('free')is not None)
            lows=[];highs=[];zero=False
            if free[-1]:
                for branch in [0,1]:
                    value=self.optimize('min',branch)
                    if value is None:continue
                    lows.append(value)
                    highs.append(self.optimize('max',branch))
                    zero|=self.optimize('flat',branch)is not None
            pin.append(bool(lows));flat.append(zero)
            if lows:
                minima.append(min(lows,key=lambda u:u['W']))
                maxima.append(max(highs,key=lambda u:u['W']))
                assert zero==(abs(minima[-1]['W'])<1e-9)
        m=min(minima,key=lambda u:u['W'])if minima else None
        M=max(maxima,key=lambda u:u['W'])if maxima else None
        obj=dict(free=category(free,reps),pin=category(pin,reps),flat=category(flat,reps),
                 minimum=m,maximum=M,per_feasible_cell_W=[[v['W'],w['W']]for v,w in zip(minima,maxima)],
                 LP_calls=dict(self.calls),error=max(self.errors,default=None))
        obj['positive_test']=obj['free']['category']in ('left','right')and any(flat)
        return obj

def main():
    assert __debug__
    tables={};pairs=[]
    for src,sheet,x,groups,meta in read():
        table=profile(x)
        tables[sheet]=dict(source=src,x=list(map(str,x)),columns=list(groups),**table,**meta)
        reps=list(map(F,table['representatives']))
        for first,second in combinations(groups,2):
            for H,d in SETTINGS:
                lp=LP(x,groups[first],groups[second],H,d)
                obj=lp.trace(reps)
                print(sheet,first,second,H,obj['free']['category'],obj['pin']['category'],
                      obj['flat']['category'],[obj[t]['W']if obj[t]else None for t in ('minimum','maximum')],flush=True)
                pairs.append(dict(source=src,sheet=sheet,first=first,second=second,H=H,d=d,**obj))
    assert len(pairs)==36 and sum(t['total']for t in tables.values())==377
    result=dict(order='r increases. Even positions are ties or coverage boundaries, odd positions are arithmetic midpoints. The second curve uses x/r. The first is on original x. Left means r<1, right means r>1. A cell of W is listed for each pin=1 bit in order.',
                tables=tables,pairs=pairs,maximum_error=max(obj['error']or 0 for obj in pairs),
                total_evaluated=sum(len(v['pin']['mask'])for v in pairs),
                total_LPs=sum(sum(v['LP_calls'].values())for v in pairs))
    print(result['total_evaluated'],result['total_LPs'],result['maximum_error'])
    Path('independent.json').write_bytes((json.dumps(result,indent=1,allow_nan=False)+'\n').encode())
if __name__=='__main__':main()
