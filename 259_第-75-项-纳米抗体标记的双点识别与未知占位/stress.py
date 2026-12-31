"""Sensitivity to nominal frame and radius. Independent distance sweep."""
from score import *
from itertools import accumulate
def main():
    S=inputs();data=[];summary=[];gridcurve=[]
    for t,dx,dy in [(a,0,0)for a in [0,5,-5,10,-10,15,-15,22.5,-22.5,45,-45]]+[(0,d*cos(t*pi/4),d*sin(t*pi/4))for d in [1,2]for t in range(8)]:
        for s,W in audit(S,'filtered','input',5,dx,dy,t):
            data.append([s,t,dx,dy,*core(W)[-3:]])
            if t or dx or dy:continue
            for mode in ['raw','equalized','equal_points']:
                V=[r for r in W if mode!='equal_points'or r[1]==r[2]]
                events=defaultdict(float)
                for i,n,m,k,*_,z in V:
                    for j,zz in enumerate(z):
                        hist=[0]*12;M=len(zz);K=k if mode=='equalized' else M
                        for slot,d,u,v in sorted(zz,key=lambda t:t[1]):
                            if d>=5:break
                            c=hist[slot];hist[slot]+=1
                            events[d]+=(2*j-1)*comb(M-c-1,K-1)/comb(M,K) if K else 0
                tot=area=plus=minus=prev=0.;a=0
                for d in sorted(events)+[5.]:
                    while a<=500 and a/100<=d:
                        gridcurve.append([s,mode,a/100,tot/len(V)])
                        a+=1
                    area+=(d-prev)*tot
                    if tot>1e-9:plus+=d-prev
                    if tot< -1e-9:minus+=d-prev
                    tot+=events[d];prev=d
                summary.append([s,mode,len(V),area/5/len(V),plus,minus,5-plus-minus])
    write('stress','sample rotation dx dy hit_gain even_gain loss_gain',data)
    write('thresholds','sample type radius gain',gridcurve)
    write('spans','sample type N integral positive_nm negative_nm tied_nm',summary)
if __name__=='__main__':main()
