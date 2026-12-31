from public import *
from dual import *
# Infer bounds from group medians, using conservative outward rounding.
rows=read('source/medians')
for r in rows:assert int(r['n1'])+int(r['n2'])==175
def counts(v,below):
    return max(sum((int(r['n'+j])+1)//2 for j in ('1','2') if
              (F(r['median'+j])<v if below else F(r['median'+j])>v))for r in rows)
med=[]
for i in range(1,176):
    l,u=allowed(i,'all')
    for z,below,need in [(l,False,176-i),(u,True,i)]:
        if abs(z)==1000:continue
        v=68+F(z,10);q=counts(v,below)
        assert q>=need,(i,v,below,q,need)
        med.append(dict(position=i,direction='at_most'if below else 'at_least',value=v,
                required=need,available=q))
save('median_checks',med)
res=[]
for n,d,h in cells():
    m=grid(n,d,X,lam=570,mu=26,eta=66,model='plain')
    low=certify(m,n,d,lam=570,mu=26,eta=66)
    res.append(dict(n=n,d=d,h=h,no_median_upper=(highysum(d)-low)/d))
save('without_medians',res)
print('no median not negative',[(r['n'],r['d'],float(r['no_median_upper']))for r in res if r['no_median_upper']>=0])
