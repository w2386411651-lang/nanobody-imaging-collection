import csv,math
from pathlib import Path
from fractions import Fraction as F
from statistics import mean,median,pstdev,stdev
from network import *
def read(x):return list(csv.DictReader(Path(x+'.csv').read_text(encoding='utf-8-sig').splitlines()))
def write(x,fields,rows):
    with open(x+'.csv','w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(fields.split());w.writerows(rows)
def fmt(x):return format(float(x),'.10g')
def tab(use='vector',e=0,keep='ABCD',n14='drop'):
    t=defaultdict(dict)
    for s in read('source/raster'):
        i,j=s['id'],s['column']
        if j in keep and (i!='N14'or n14!='drop'):
            v=F(s['value']);h=e*F(s['pixel_nM']);t[i][j]=(max(0,v-h),v+h)
    if use=='vector':
        for s in read('source/vector'):
            i,j=s['candidate_id'],s['column']
            if j in keep and (s['pair']in ('CA','DB') or j=='U'):
                v=F(s['value']);h=e*F(s['pixel_nM']);t[i][j]=(max(0,v-h),v+h)
    if n14=='restore'and 'A'in keep:t['N14']['A']=(F(1170),F(1170))
    return {i:r for i,r in t.items()if len(r)>1}
def sub(t,cols):return {i:d for i,r in t.items()if len(d:={j:b for j,b in r.items()if j in cols})>1}
def mono(t,a,b):
    r=[(x[a][0],x[b][0],k)for k,x in t.items()if a in x and b in x]
    w=max((u[1]/v[1],u[2],v[2])for u in r for v in r if u[0]<=v[0])
    return math.sqrt(w[0]),w[1],w[2]
