"""Independent horizontal-slice criterion and numerical challenge cases."""
from geometry import *
from random import Random
def alternative(u,w,f,t):
    # Maximum of sqrt(t^2-y^2)+t sqrt(1+(w+y)^2/(f^2-t^2)), 0<=y<=t
    if t>=f:return False
    if not t:return u>0
    h=sqrt((f-t)*(f+t))
    lo=0;hi=t
    for _ in range(53):
        y=(lo+hi)/2
        if t*(w+y)*sqrt(max(0,(t-y)*(t+y)))>y*h*hypot(h,w+y):lo=y
        else:hi=y
    return u>sqrt(max(0,(t-lo)*(t+lo)))+t*hypot(h,w+lo)/h
def run():
    rng=Random(51807)
    trials=[(1,0,1),(2,0,1),(sqrt(2),0,1),(1,5,2),(62,75,75)]
    for _ in range(1800):
        trials.append((10**rng.uniform(-1,1),0. if rng.random()<.2 else 10**rng.uniform(-1,1),10**rng.uniform(-1,1)))
    error=0
    for u,w,f in trials:
        a,b,c=complex(-u,w),complex(-f,0),complex(f,0)
        t,Q=tie(a,b,c)
        assert alternative(u,w,f,t*(1-1e-8)) and not alternative(u,w,f,t*(1+1e-8))
        g=dict(enumerate((a,b,c)))
        error=max(error,residual(g,(t,(0,1,2),Q)))
        theta=rng.random()*6.28;T=lambda p:p*complex(cos(theta),sin(theta))+6j-5
        assert abs(tie(T(a),T(b),T(c))[0]-t)<1.e-10
    assert error<1e-10
    assert not pairs({0:0j,1:20+0j})[0] and not pairs({0:0j,1:1+0j,2:-1+0j})[0]
    assert critical({0:0j,1:16+0j},0,1)[0][0]==2
    def gap(x,y):return hypot(x-75,y)-hypot(x+75,y)
    assert min(gap(-37,75),gap(-87,75))>50>gap(-38,82)
    assert tie(complex(-62,75),-75+0j,75+0j)[0]<25
    print('Independent slice checks passed for',len(trials),'triples.')
if __name__=='__main__':run()
