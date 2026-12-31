"use strict";
// Integer assignment certificates. The Python verifier does not use this solver.
const fs=require("node:fs"),zlib=require("node:zlib");
const {x,y}=require("./inputs.json").survey;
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

function analyze(n,cap,k,price,seq) {
 const R=rng(n),xx=R.map(i=>2*i+1-n),yy=xx.map((a,i)=>i>=n-cap?n-cap:a);
 const leaves={};
 const base=xx.map(a=>yy.map(b=>-a*b));
 let count=0,ok=-Infinity;
 function go(T={},p=0,xm={},ym={},path=[]) {
  const min=(d,j)=>Math.max(0,...Object.keys(d).filter(b=>+b<=j).map(b=>d[b]));
  const max=(d,j,m)=>Math.min(m,...Object.keys(d).filter(b=>+b>=j).map(b=>d[b]));
  const A=R.map(()=>n),B=R.map(()=>0);
  for(let [i,t] of Object.entries(T)){
    let g=+i,xlo=X[g]-max(xm,g,175-n),xhi=X[g+1]-min(xm,g+1);
    let ymax=t<0?0:Y[t]-min(ym,t),ymin=t<2?0:Math.max(0,Y[t-2]-max(ym,t-2,179-n));
    if(ymax<xlo-k||ymin>xhi+k)return;
    for(let h=0;h<xlo;h++)A[h]=Math.min(A[h],ymax);
    for(let h=xhi;h<n;h++)B[h]=Math.max(B[h],ymin);
  }
  count++;
  const c=base.map((row,i)=>row.map((v,j)=>v-(j<B[i]||j>=A[i]?price:0)));
  const {S,u,v}=hung(c);const est=S+price*k;
  if(est<0&&BigInt(est)**2n*40000n>3481n*BigInt(Q(n))*BigInt(Q(n)-Q(cap))){leaves[path.join("/")]=[u,v];ok=Math.max(ok,est);return;}
  if(p===seq.length)throw Error("unresolved "+path);
  const act=seq[p];
  if(typeof act==='string'){
    let h=Number(act.slice(1)),x=act.startsWith('x'),z=x?xm:ym;
    for(let m=min(z,h);m<=max(z,h,(x?175:179)-n);m++)go(T,p+1,x?{...xm,[h]:m}:xm,x?ym:{...ym,[h]:m},[...path,m]);
  }else{
    const g=act;
    for(let t of [-1,0,1,2,3,4,5,6,7,8,9,12]){
     if(Object.entries(T).some(([b,d])=>b<g?d>t:d<t))continue;
     go({...T,[g]:t},p+1,xm,ym,[...path,t]);
    }
  }
 }
 go();
 console.log({n,k,count,ncert:Object.keys(leaves).length,ok});
 return {n,k,leaves};
}

const cert=[];
for(let n=173;n<=175;n++)for(const k of [0,5])
  cert.push(analyze(n,k?n-98:0,k,50000,[3,2,4,"y4","x3",1,0]));
fs.writeFileSync("certificates.json.gz",zlib.gzipSync(JSON.stringify(cert),{level:9}));
