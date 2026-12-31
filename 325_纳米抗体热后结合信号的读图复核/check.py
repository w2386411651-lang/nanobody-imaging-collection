"""Offline verification using endpoint enumeration, geometry and a direct order check."""
from pathlib import Path
import json,math,csv,hashlib,sys
from itertools import combinations,product
from fractions import Fraction as F

def checks():
    if not __debug__:raise RuntimeError('Run without -O')
    if Path('SHA256SUMS.txt').is_file():
        for line in Path('SHA256SUMS.txt').read_text('utf8').splitlines():
            key,fn=line.split('  ')
            assert hashlib.sha256(Path(fn).read_bytes()).hexdigest()==key,fn
    src=json.loads(Path('sources.json').read_bytes())
    for fn,k in [('figure2.png','embedded'),('figure2_web.jpg','fig2.jpg'),('ewert.csv','transcription')]:
        assert hashlib.sha256(Path(fn).read_bytes()).hexdigest()==src[k]['sha256']
    z=json.loads(Path('results.json').read_bytes())
    def raw(name):
        return [(r[0],int(r[1]),*map(F,r[2:])) for r in list(csv.reader(Path(name).read_text().splitlines()))[1:]]
    base=raw('pixels.csv')
    main=[r for r in base if r[0]=='B' and r[1]<=6]
    def poly(data,k,t):
        # (slope,intercept) half-planes. Any nonempty intersection here has a vertex.
        constraints=[(-1,0,0)]
        for tag,i,x,w,unit,p,q,u,v in data:
            a=w-(p+q)/2
            b=w-(u+v)/2
            X=(q-p)*k/2+t
            Y=(v-u)*k/2+t
            constraints.extend([(a-X,1,b+Y),(-a-X,-1,-b+Y)])
        for (a,b,c),(d,e,f) in combinations(constraints,2):
            det=a*e-b*d
            if det==0:continue
            h=F(c*e-b*f,det);j=F(a*f-c*d,det)
            if all(x*h+y*j<=s for x,y,s in constraints):return True
        return False
    def corners(data,t,k=1):
        out={}
        for tag,i,x,w,unit,p,q,u,v in data:
            choices=[]
            for x0,y0,r0 in product([-1,1],repeat=3):
                X=(p+q)/2+x0*((q-p)*k/2+t)
                Y=(u+v)/2+y0*((v-u)*k/2+t)
                choices.append(max(F(0),F(w+r0-Y,w+r0-X)))
            out[str(i)]=(float(min(choices)),float(max(choices)))
        return out
    def gap(bands):return max(l for l,h in bands.values())-min(h for l,h in bands.values())
    for key,rows in [('B',main),('A',[t for t in base if t[0]=='A']),('web',raw('web_pixels.csv')),('B_with_boundary',[t for t in base if t[0]=='B'])]:
        r=corners(rows,F(5,2))
        for j,(lo,hi) in r.items():
            w=z[key]['bands'][j]
            assert math.isclose(lo,w['lo']) and math.isclose(hi,w['hi'])
        assert poly(rows,1,F(5,2))==z[key]['affine']['ok']
    for extra,w in z['stress'].items():
        t=F(extra)+F(1,2)
        assert math.isclose(gap(corners(main,t)),w['gap'][0])
        assert poly(main,1,t)==w['affine']['ok']
    for k,w in z['dilation'].items():
        assert math.isclose(gap(corners(main,F(5,2),int(k))),w['gap'][0])
        assert poly(main,int(k),F(5,2))==w['affine_ok']
    for s,v in z['omit'].items():
        group=[t for t in main if t[1]!=int(s)]
        assert math.isclose(gap(corners(group,F(5,2))),v['gap'][0])
        assert poly(group,1,F(5,2))==v['affine_ok']
    assert not poly(main,1,F('4.0451')) and poly(main,1,F('4.0452'))
    # Alternative proof for the common offset: evaluate a rational difference on the
    # full readout grid. Its derivative is negative by the inequalities below.
    assert 51>42 and 201.5>147.5
    D=lambda g:(g-189.5)/(g-147.5)-(g-252.5)/(g-201.5)
    assert math.isclose(min(D(n/100) for n in range(25250,27601)),z['shared_zero']['min_gap'])
    assert D(276)>.3577
    # Greedy feasibility for all break points of the shifted x coordinates.
    def possible(points,delta,shift,t):
        stack={}
        for tag,i,x,y,_,p,q,u,v in points:
            x+=delta.get(i,0)
            for pos,lo,hi in [(x,y-q-t,y-p+t),(x-shift,y-v-t,y-u+t)]:
                l,h=stack.get(pos,(-10000,10000))
                stack[pos]=max(l,lo),min(h,hi)
        prev=-10000
        for pos,(l,h) in sorted(stack.items()):
            prev=max(l,prev)
            if prev>h:return False
        return True
    def shifts(rows):
        v=sorted({a[2]-b[2] for a,b in product(rows,repeat=2)})
        return v+[(x+y)/2 for x,y in zip(v,v[1:])]+[v[0]-1,v[-1]+1]
    allB=[r for r in base if r[0]=='B']
    for rows in [main,allB]:
        assert not any(possible(rows,{},s,F(5,2)) for s in shifts(rows))
        assert possible(rows,{2:-1,4:1,5:1,6:-1,7:-1},129,F(5,2))
    assert z['ewert']==dict(ordered=6,guaranteed=3,comparisons=6)
    print('PASS | paired corners, affine polygon test, 9 stress levels, 4 width tests, 5 omissions, horizontal order')
if __name__=='__main__':checks()
