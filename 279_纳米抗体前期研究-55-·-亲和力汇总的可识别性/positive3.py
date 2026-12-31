"""Independent n=3 impossibility certificates. Run from the project root.
Only means and SEMs are read from the selected anonymous rows. Exact rational
arithmetic certifies whole boxes. No individual triplicates are reconstructed.

Write x_i=X+2u*cos(theta+2*pi*i/3), z_i=Z+2w*cos(phi+2*pi*i/3).
These span all real triples with the stated means and SEMs. If y_i=x_i*z_i
then Y=X*Z+2*u*w*cos(theta-phi). Its centered frequency-one coefficient is

  Z*u*exp(i*theta) + X*w*exp(i*phi) + u*w*exp(-i*(theta+phi))

and the modulus of this coefficient is v. Thus
  (Z*u)^2 + (X*w)^2 + X*Z*(Y-X*Z) <= (v+u*w)^2.

Also product_i x_i = X^3 - 3*X*u^2 + 2*u^3*cos(3*theta).
Strict positivity implies X/u > 1 and cos(3*theta) > g(X/u) for
g(t)=(3*t-t^3)/2, decreasing for t>=1. Likewise for Z/w. A positive
lower bound L on the sum of the two cosines must satisfy
  L^2 < |exp(3i*theta)+exp(3i*phi)|^2
      = 2+2*(4*rho^3-3*rho) <= 2+6*abs(rho),
where rho=cos(theta-phi). The code checks these necessary inequalities.
"""
from fractions import Fraction as Q
from pathlib import Path
import csv


def read(name, key):
    with Path('source',name+'.csv').open(encoding='utf-8-sig', newline='') as f:
        row, = [r for r in csv.DictReader(f) if r['row']==str(key)]
    assert int(row['n'])==3
    return row


def box(row,width):
    def interval(s):
        d,_,e=s.lower().partition('e')
        radius=width*Q(10)**(int(e or 0)-len(d.partition('.')[2]))
        return Q(s)-radius,Q(s)+radius
    B=tuple(interval(row[k]) for k in 'XYZuvw')
    assert all(low>0 for low,_ in B)
    return B


def angle(B):
    (a,A),(b,D),(c,C),(u,U),_,(w,W)=B
    def g(t):
        return (3*t-t**3)/2
    assert A>u and C>w
    L=g(A/u)+g(C/w)
    assert L>0
    rho_abs_max=max(abs(b-A*C),abs(D-a*c))/(2*u*w)
    return L*L-(2+6*rho_abs_max)


def residual(B):
    (a,A),(b,D),(c,C),(u,U),(v,V),(w,W)=B
    # Minimize the squared necessary inequality's left minus right.
    # First substitute the smallest Y=b and largest v=V.
    # Partial derivative in w' divided by 2 is w'*(X^2-u'^2)-u'*V.
    if w*(a*a-U*U)>U*V:
        t=w
    elif W*max(0,A*A-u*u)<u*V:
        t=W
    else:
        raise ArithmeticError('Inconclusive derivative in w')
    # Partial derivative in u' divided by 2 is u'*(Z^2-t^2)-t*V.
    assert u*(c*c-t*t)>t*V
    # Set u'=u. Separate concavity in X and Z now puts a minimum
    # at one of the four corners, even if that corner is not realizable.
    assert a>u and c>t
    f=min((x*t)**2+(z*u)**2+x*z*(b-x*z)-(V+u*t)**2
          for x in (a,A) for z in (c,C))
    return f/V**2


def verify():
    if not __debug__:
        raise RuntimeError('Run without -O for rigorous checks')
    checks=(('reported',7,angle),('reported',8,residual),('external',7,residual))
    for name,key,certificate in checks:
        row=read(name,key)
        for width in (Q(1,2),Q(1)):
            margin=certificate(box(row,width))
            assert margin>0
            print(name,key,'width',width,certificate.__name__,
                  'incompatible, positive certificate margin',margin)


if __name__=='__main__':
    verify()
