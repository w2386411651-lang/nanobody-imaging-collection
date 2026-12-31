"""Only published panel coordinates. Do not infer concealed markers or identities."""
from fractions import Fraction as F
from itertools import product,combinations

def visible(im):
    rgb=im.convert('RGB')
    assert rgb.size==(1280,720)
    # 40,50,60,70,80 °C ticks. Rightmost edge of panel B has no label.
    for x0,x80,xmax in [(237,538,532),(635,901,928)]:
        dark={(x,y) for x in range(x0+8,xmax) for y in range(40,263)
              if min(rgb.getpixel((x,y)))<225}
        points=[]
        while dark:
            start=dark.pop()
            part=[start]
            for x,y in part:
                for q in product(range(x-1,x+2),range(y-1,y+2)):
                    if q in dark:
                        part.append(q)
                        dark.remove(q)
            xs,ys=zip(*part)
            w,h=max(xs)-min(xs)+1,max(ys)-min(ys)+1
            if 9<=w<=12 and 9<=h<=12 and abs(w-h)<=1 and 18<=len(part)<=115:
                points.append(((min(xs)+max(xs))/2,(min(ys)+max(ys))/2))
        points.sort()
        assert all((x-u)**2+(y-v)**2>=10**2 for (x,y),(u,v) in combinations(points,2))
        yield points,[(F((x-x0)*40)/(x80-x0)+40,F((270-y)*50)/231+30)
                      for x,y in points],(F(40,x80-x0),F(50,231))
