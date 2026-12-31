"""Post hoc constructive checks. Not global optima."""
from bounds import *
def find(j,mode,e,s=1):
    d=samples(j,mode);u=list(d.values());n=len(u)
    def arg(i,a,b):
        x,y,ex,ey=u[i]
        if y+b*ey<=0:return None
        return log(x+a*ex),log(y+b*ey)
    def gap(p):return sum(fh(p,s))-sum(fh(p,0))
    opts=[{(a,b):arg(i,a,b)for a in [-e,0,e] for b in [-e,0,e]if arg(i,a,b)} for i in range(n)]
    best=inf
    for init in range(4):
        state=[list(w)[init%len(w)]if init!=0 else(0,0) for w in opts]
        p=[w[k]for w,k in zip(opts,state)]
        r=gap(p)
        for step in range(8):
            old=r
            for i in (range(n)if (init+step)%2==0 else reversed(range(n))):
                for k,v in opts[i].items():
                    h=gap(p[:i]+[v]+p[i+1:])
                    if h<r-1e-12:state[i]=k;p[i]=v;r=h
            # Equal plotted ordinates may have to move together at a median tie.
            for y0 in sorted({t[1] for t in u}):
                ids=[i for i,v in enumerate(u) if v[1]==y0]
                if len(ids)<2:continue
                for b in [-e,0,e]:
                    trial=p[:]
                    for i in ids:trial[i]=arg(i,state[i][0],b)
                    if None not in trial and gap(trial)<r-1e-12:
                        r=gap(trial);p=trial
                        for i in ids:state[i]=(state[i][0],b)
            if old-r<1e-11:break
        if r<best:best=r;sol=state
    return best,[(j,mode,e,s,i,a,b)for i,(a,b)in zip(d,sol)]
def counter():
    o=[];k=[]
    for j in 'AB':
        for mode in ['main','labels']:
            for e in [1,2]:
                v,r=find(j,mode,e);o+=r;k.append([j,mode,e,f(v)]);print(*k[-1])
    write('scenarios','series mode px slope id dx_px dy_px',o)
    write('constructed','series mode px attained',k)
if __name__=='__main__':counter()
