"""One-at-a-time stress tests. These thresholds are sufficient."""
from dual import *
from public import *
D={(int(r['n']),int(r['d'])):int(r['cost'])for r in read('contrasts')}
v=[]
def stress(label,value,matrix=D,rho=F(295,1000),pad=0,extra=0,short=0,allow=F(0),wide=F(0)):
    r=[]
    for n,d,h in cells():
        if short:
            m=n-short
            cm=A(n)-A(m)+Cmax(m,h-short)
        else:cm=Cmax(n,h,rho,extra)
        low=certify(matrix[n,d],n,d,S=Sx0-wide,Q=Qx1+wide,)+F(80,100000)*(Cmax(n,h)-cm)
        up=highysum(d)+F(pad,10)*(98-d)+allow+wide
        r.append(((up-low)/d,n,d))
    gap,n,d=max(r)
    v.append(dict(test=label,value=value,upper=gap,n=n,d=d,negative=int(gap<0)))
for a in range(0,21):stress('omitted',a,short=a)
for a in range(280,551):stress('rho_ceiling',F(a,1000),rho=F(a,1000))
for j in range(0,16):stress('upper_distinct',j,extra=j,allow=F(j,10))
for j in range(0,13):stress('aggregate_padding',F(j,2),wide=F(j,2))
for pad in (0,1,2,3,4,5):
    stress('bin_padding',F(pad,10),D if not pad else {(n,d):grid(n,d,X,pad=pad)for n,d in D},pad=pad)
for label in dict.fromkeys(a['test']for a in v):
    r=[a for a in v if a['test']==label]
    print(label,'last pass',max((float(a['value'])for a in r if a['negative']),default=None))
    print([(float(a['value']),round(float(a['upper']),5))for a in r if label!='rho_ceiling'or int(a['value']*1000)%20==0][:24])
save('stress',v)
