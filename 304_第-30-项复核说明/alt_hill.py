"""Independent numerical audit: 18 aggregate binding comparisons, pinned zero.
No imports from the main solver. The prior independent workbook reader uses
openpyxl on y and the XML x decimals. All curves in one pair have equal x.

Variables (A0, A1, t0, t1, s): A_i=a_i/D_i, t_i=(K_i/g)^h, where g is the
geometric mean of the first and last positive concentrations. A strictly
positive solution exists exactly when the LP's common margin s, bounded by
1 and by all A_i,t_i, can be made positive. This is a numerical check only.
"""
from independent import read, stats, SETTINGS
from itertools import combinations
from collections import Counter
from pathlib import Path
import json,math
import numpy as np
from scipy.optimize import linprog

KEYS=['any','same_K','inside','half']
TOL=1e-10

class Audit:
    def __init__(self,x,y1,y2,H,d,h):
        self.H,self.d,self.h=H,d,h
        self.low=float(x[1]/x[-1])**(h/2)
        self.high=1/self.low
        self.g=math.sqrt(float(x[1]*x[-1]))
        self.lim=float(x[-1]/(2*x[1]))**h
        self.u=[float(t/x[-1])**h*self.high for t in x[1:]]
        self.data=[stats(y1),stats(y2)]
        e=np.eye(5)
        self.e=e
        self.M=[]
        self.rhs=[]
        self.lp_calls=0
        self.errors=[]
        self.margins=[]
        def row(coef,rhs):
            self.M.append(coef)
            self.rhs.append(rhs)
        for i in [0,1]:
            D,blank,p=self.data[i]
            for (l,r),u in zip(p[1:],self.u):
                # l-d <= A_i*u/(t_i+u) <= r+d
                row(-e[i]+e[i+2]*((l-d)/u),-(l-d))
                row(e[i]-e[i+2]*((r+d)/u),r+d)
            row(e[4]-e[i],0)
            row(e[4]-e[i+2],0)
            j=1-i
            row(e[i]-e[j]*(H*self.data[j][0]/D),0)
            # Balanced coefficients for widely spaced doses.
            row(e[i+2]/math.sqrt(self.lim)-e[j+2]*math.sqrt(self.lim),0)
        self.M=np.asarray(self.M);self.rhs=np.asarray(self.rhs)
    def solve(self,mode='any',coverage=None):
        l=self.low if mode=='inside' else 0.
        u=self.high if mode in ['inside','half']else None
        if coverage is not None:
            assert mode=='any' and 0.<coverage<1.
            u=self.high*(1.-coverage)/coverage
        eq=(self.e[2]-self.e[3]).reshape(1,-1)if mode=='same_K' else None
        r=linprog(-self.e[4],A_ub=self.M,b_ub=self.rhs,A_eq=eq,b_eq=[0.]if eq is not None else None,
                  bounds=[(0.,None)]*2+[(l,u)]*2+[(0.,1.)],method='highs-ds',
                  options={'primal_feasibility_tolerance':TOL,'dual_feasibility_tolerance':TOL})
        self.lp_calls+=1
        assert r.status in (0,2),(mode,coverage,r.message)
        if r.status==2 or r.x[4]<=0:return None
        z=r.x
        assert min(z)>0
        spans=[self.data[i][0]for i in range(2)]
        a=[float(z[i]*spans[i])for i in range(2)]
        T=[float(z[i+2]*self.g**self.h)for i in range(2)]
        ratio=a[0]/a[1]
        shift=(T[1]/T[0])**(1/self.h)
        bound=self.lim**(1/self.h)
        c=min(self.high/(self.high+t)for t in z[2:4])
        errors=[1/self.H-ratio,ratio-self.H,shift/bound-1,1/(bound*shift)-1,0.]
        if coverage is not None:errors.append(coverage-c)
        if mode=='same_K':errors.append(abs(shift-1))
        if mode in ['inside','half']:errors.append(.5-c)
        if mode=='inside':errors.append(1-min(z[2:4])/self.low)
        for i in range(2):
            D,zero,rows=self.data[i]
            for (ql,qr),x in zip(rows[1:],self.u):
                y=(a[i]/D)*x/(x+z[i+2])
                errors.extend([ql-self.d-y,y-qr-self.d])
        err=float(max(errors))
        assert err<1.e-7,(err,mode,coverage,z,T)
        self.errors.append(err)
        self.margins.append(float(z[4]))
        return dict(a=a,T=T,beta=ratio,r=shift,margin=float(z[4]),coverage=float(c),max_error=err)
    def sweep(self):
        fits={k:self.solve(k)for k in KEYS}
        ok={k:(v is not None)for k,v in fits.items()}
        assert not ok['inside'] or ok['half']
        assert not any(ok.values())or ok['any']
        bracket=None
        if ok['any']:
            lo,hi=0.,1.
            saved=fits['any']
            for j in range(24):
                m=(lo+hi)/2
                w=self.solve(coverage=m)
                if j==0:assert (w is not None)==ok['half']
                if w is not None:lo=m;saved=w
                else:hi=m
            bracket=[lo,hi]
            fits['near_limit']=saved
            assert lo-1.e-7<=saved['coverage']<=hi+1.e-7
        return dict(**ok,coverage_bracket=bracket,lp_calls=self.lp_calls,
                    smallest_positive_margin=min(self.margins,default=None),
                    largest_error=max(self.errors,default=None),fits=fits)

def main():
    assert __debug__
    out=[];total=0
    for src,sheet,x,groups,meta in read():
        total+=meta['total']
        for first,second in combinations(groups,2):
            for H,d in SETTINGS:
                for h in [1,2]:
                    obj=Audit(x,groups[first],groups[second],H,d,h).sweep()
                    item=dict(source=src,sheet=sheet,first=first,second=second,H=H,d=d,h=h,**obj)
                    out.append(item)
    assert len(out)==72 and total==377
    counts={}
    for H,d in SETTINGS:
        for h in [1,2]:
            sub=[u for u in out if (u['H'],u['h'])==(H,h)]
            counts[f'H={H},h={h}']={k:sum(u[k] for u in sub)for k in KEYS}
            print(H,h,counts[f'H={H},h={h}'])
            for u in sub:
                if u['sheet']=='Fig 1b'and u['second']=='N:P':
                    print(u['first'],[u[k]for k in KEYS],u['coverage_bracket'])
    summary=dict(readings=total,comparisons=18,counts=counts,LP_calls=sum(v['lp_calls']for v in out),
        max_checked_error=max(v['largest_error']or 0. for v in out),
        min_positive_margin=min(v['smallest_positive_margin']for v in out if v['any']))
    print(summary)
    report=dict(method='Floating-point scipy HiGHS dual simplex. Positive margin s<=A_i,t_i,1. Coverage bisection over [0,1] in 24 steps. The bracket is numerical, not rigorous. A unit upper endpoint need not be attained. The second curve uses x/r. Null entries indicate infeasibility or non-applicability.',
                summary=summary,pairs=out)
    Path('alt_hill.json').write_bytes((json.dumps(report,indent=1,allow_nan=False)+'\n').encode())
if __name__=='__main__':main()
