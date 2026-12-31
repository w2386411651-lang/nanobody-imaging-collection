"use strict";
const x=[2,5,20,30,46,42,22,4,4], y=[2,3,3,17,20,19,15,12,6,1,0,0,81];
const rng=n=>Array.from({length:n},(_,i)=>i);
const cumulative=z=>z.reduce((a,b)=>[...a,a[a.length-1]+b],[0]).slice(1);
const X=cumulative(x),Y=cumulative(y);
function hung(c) {
 const n=c.length, u=c.map(row=>Math.max(...row)),v=Array(n).fill(0),p=Array(n).fill(-1),a=p.slice(),prev=p.slice(),path=p.slice(),s=p.slice();
 for(let i=0;i<n;i++){
   prev.fill(i);path[0]=i;let len=1;
   for(let j=0;j<n;j++)s[j]=u[i]+v[j]-c[i][j];
   let j;
   while(true){
     j=0;for(let l=1;l<n;l++)if(s[l]<s[j])j=l;
     const d=s[j];
     if(d){for(let l=0;l<len;l++)u[path[l]]-=d;
        for(let l=0;l<n;l++)if(s[l]>1e10)v[l]+=d;else s[l]-=d;}
     if(p[j]<0)break;
     s[j]=1e11;const k=p[j];path[len++]=k;
     for(let l=0;l<n;l++)if(s[l]<1e10){const z=u[k]+v[l]-c[k][l];if(z<s[l]){s[l]=z;prev[l]=k;}}
   }
   while(j>=0){const k=prev[j];p[j]=k;const old=a[k];a[k]=j;j=old;}
 }
 let S=0;
 for(let i=0;i<n;i++){
   if(u[i]+v[a[i]]!==c[i][a[i]])throw Error("duality");
   for(let j=0;j<n;j++)if(u[i]+v[j]<c[i][j])throw Error("dual");
   S+=u[i]+v[i];
 }
 return {u,v,a,S};
}
const Q=n=>n*(n*n-1)/3;
function run(n,cap,k,verbose=false,missing=0,price=47000) {
 const R=rng(n),xx=R.map(i=>2*i+1-n),yy=xx.map((a,i)=>i>=n-cap?n-cap:a);
 const bound=-.295*Math.sqrt(Q(n)*(Q(n)-Q(cap)));
 const base=xx.map(a=>yy.map(b=>-a*b));
 let count=0,worst=-Infinity,bad=0,wp;
 function go(A,B,T={},p=0) {
  count++;
  const c=base.map((row,i)=>row.map((v,j)=>v-(j<B[i]?price:0)-(j>=A[i]?1e7:0)));
  const {S,a}=hung(c);const est=S+price*k;
  if(est<bound)return;
  if(p===5){
    if(est>worst){worst=est;wp=T;}
    bad++;
    if(verbose&&bad<=4)console.log(T,est);
    return;
  }
  const g=[3,2,4,1,0][p],xlo=X[g]-(175-n),xhi=X[g+1];
  for(let t of [-1,0,1,2,3,4,5,6,7,8,9,12]){
    const ymax=t<0?0:Y[t],ymin=t<2?0:Math.max(0,Y[t-2]-(179-n));
    if(ymax<xlo||ymin>xhi+k)continue;
    if(Object.entries(T).some(([b,d])=>b<g?d>t:d<t))continue;
    go(A.map((v,i)=>i<xlo?Math.min(v,ymax):v),B.map((v,i)=>i>=xhi?Math.max(v,ymin):v),{...T,[g]:t},p+1)
  }
 }
 go(R.map(()=>n),R.map(()=>0));
 console.log({n,cap,k,count,bad,worst,wp,bound})
}
module.exports={hung,run,X,Y,rng,x,y,Q}
if(require.main===module)for(let n of [173,174,175]){run(n,0,0);run(n,n-98,3);}
