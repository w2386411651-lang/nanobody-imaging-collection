"""Exact proof on 48 nominal wavelengths over the union of both axis readings."""
from verify_boxes import exact_window,proofs,F
extra=[
 {204:18,223:-37,241:19},
 {235:771,227:-247,248:-407,206:-78,208:-39},
 {212:-50,226:64,241:-28,206:14},
 {211:-55,228:-8,205:-10,248:-102,233:175}]
def check_omissions():
    for (sign,op),op2 in zip(proofs,extra):
        assert not set(op).intersection(op2)
        for f in (op,op2):
            assert sum(f.values())==sum(t*w for t,w in f.items())==0
            lower=[sum(min(s*w*y for y in exact_window(t,k)) for t,w in f.items())/sum(map(abs,f.values()))
                   for s,k in zip(sign,'NDR')]
            assert min(lower)>F(1,2)
            print('bound',sign,round(float(min(lower)),7))
    w=[F(44881,100000),-F(9108,100000),-F(46011,100000)]
    assert sum(map(abs,w))==1
    steps=[x for x in range(203,251) if x not in (233,234)]
    mx=F(0)
    for t in steps:
        offset=F('-1.97533')+F('4.10809')*(t-F(sum(steps),len(steps)))/47
        for orient in [-1,1]:
            z=orient*offset+sum(min(orient*a*v for v in exact_window(t,k)) for a,k in zip(w,'NDR'))
            mx=max(mx,z)
    assert mx<F('.488')
    print('46 columns, constructive bound',float(mx))
if __name__=='__main__':check_omissions()
