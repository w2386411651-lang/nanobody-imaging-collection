from fractions import Fraction as F
from decimal import Decimal
from pathlib import Path
import csv
from itertools import combinations, product
from math import isqrt
from collections import Counter
def inp(n):return list(csv.DictReader(Path(n+'.csv').read_text(encoding='utf-8-sig').splitlines()))
def put(n,labels,rows):
    with Path(n+'.csv').open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(labels.split());w.writerows(rows)

import math
def n(q):return format(float(q),'.12g')
def avg(a):
    a=list(a);return sum(a,F(0))/len(a)
def pop(a):return math.sqrt(avg((x-avg(a))**2 for x in a))
def norm(t):return F(str(format(Decimal(t),'.15g')))
def last(x):return F(10)**((Decimal(x.numerator)/Decimal(x.denominator)).adjusted()-2)
def g(a):return math.exp(avg(math.log(x)for x in a))
def assertclose(a,b):assert math.isclose(float(a),float(b),rel_tol=1e-12,abs_tol=1e-28),(a,b)
