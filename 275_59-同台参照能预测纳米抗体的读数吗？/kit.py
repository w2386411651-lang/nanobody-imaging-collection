from pathlib import Path
import math,csv,statistics as st
from itertools import combinations,product
from collections import defaultdict
from math import log,exp,sqrt,inf
from statistics import median as med,mean
def read(file):return list(csv.DictReader(Path(file+'.csv').read_text(encoding='utf-8-sig').splitlines()))
def write(file,head,rows):
    with open(file+'.csv','w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(rows)
def f(x):return format(float(x),'.10g')
def cells(file,keys,values):return {tuple(z[k]for k in keys.split()):tuple(float(z[k])for k in values.split())for z in read('source/'+file)}
R=cells('fig4','id col','x_um pixel_um')
C=cells('coords','fig col candidate_id','xval yval ex ey')
S=cells('raster','id column','value pixel_nM')
V=cells('vector','pair column candidate_id','value pixel_nM')
ids=sorted({k for k,j in R})
def cross(i,j):return C['12',j,i]
def ref(i,j):
    if ('12',j,i) in C:return cross(i,j)[::2]
    if ('5','B',i)in C:return C['5','B',i][int(j=='B')::2]
    return R[i,j]
def target(i,j):
    if i=='N14':
        if j=='A':return 1170.,.5
        return S[i,j]
    return V['CA'if j in 'AC'else 'DB',j,i]
def samples(j,mode='main'):
    d={}
    for i in ids:
        if i=='N14'and mode not in ['restore','all']:continue
        if i=='N14'and j=='A'and mode!='restore':continue
        a='A'if j in 'AC'else 'B'
        (x,ex),(y,ey)=ref(i,a),target(i,j)
        if mode in ['labels','ref4']:x,ex=R[i,a]
        if mode in ['labels','resp10']:y,ey=S[i,j]
        if mode=='fig12':
            if ('12',j,i)not in C:continue
            x,y,ex,ey=cross(i,j)
        if mode=='fig5':
            if ('5','B',i)not in C:continue
            x,ex=C['5','B',i][int(a=='B')::2]
        assert min(x,y)>0
        d[i]=(x,y,ex,ey)
    return d
def point(d):return [(log(x),log(y)) for x,y,_,_ in d.values()]
def median(x):
    a=sorted(x);return .5*(a[len(a)//2]+a[(len(a)-1)//2])
def interval(d,e):
    def L(x):return log(x)if x>0 else -inf
    return [(L(x-e*a),log(x+e*a),L(y-e*b),log(y+e*b))for x,y,a,b in d.values()]
