// Exact Z[t] arithmetic, t^2=1-t, t=(sqrt(5)-1)/2. Node.js, no packages.
const add=(x,y)=>[x[0]+y[0],x[1]+y[1]], neg=x=>[-x[0],-x[1]], sub=(x,y)=>add(x,neg(y)), mul=(x,y)=>[x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]-x[1]*y[1]], sc=(x,k)=>[x[0]*k,x[1]*k], one=[1n,0n], zero=[0n,0n], t=[0n,1n], a=[2n,1n];
const sign=([x,y])=>{const u=2n*x-y,v=y;if(u>=0n&&v>=0n)return u===0n&&v===0n?0:1;if(u<=0n&&v<=0n)return -1;let s=u*u-5n*v*v;return u>0n?(s>0n?1:-1):(s>0n?-1:1)};
let C=[[1n]], S=[[1n]], G=[one],F=[one];let checks=0, pathChecks=0, controls=0, stronger=[];
for(let m=1;m<=48;m++){
 C[m]=Array.from({length:m+1},(_,k)=>(C[m-1][k-1]||0n)+(C[m-1][k]||0n));
 S[m]=Array.from({length:m+1},(_,k)=>(S[m-1][k-1]||0n)+BigInt(k)*(S[m-1][k]||0n));
 F[m]=sc(mul(a,F[m-1]),-BigInt(m));
 let x=one;for(let k=1;k<m;k++)x=add(x,sc(mul(t,G[k]),C[m][k]));G[m]=mul(a,x);
 let y=zero;for(let k=1;k<=m;k++)y=add(y,sc(F[k],S[m][k]));if(sign(sub(y,sc(G[m],m%2?-1n:1n)))!==0)throw Error("moment");checks++;
 if(m>=3){const b=10000n;let l=0n,h=BigInt(3*m)*b;const mom=r=>sign(sub([r**BigInt(m),0n],sc(G[m],b**BigInt(m))));
 while(h-l>1n){let mid=(h+l)/2n;if(mom(mid)>=0)h=mid;else l=mid}let r=h;
 const det=r=>{let M=BigInt(m),rr=r*r,bb=b*b;return sign(add(sub(sub(sub([r**(2n*M),0n],sc(mul(G[1],G[1]),bb*r**(2n*M-2n))),sc(mul(G[m-1],G[m-1]),b**(2n*M-2n)*rr)),sc(mul(G[m],G[m]),b**(2n*M))),sc(mul(mul(G[1],G[m-1]),G[m]),2n*b**(2n*M))))};
 if(mom(r)<=0||mom(r-1n)>=0)throw Error("root bracket");checks+=2;
 if(det(r)<0){let lo=r,hi=BigInt(3*m)*b;if(det(hi)<0)throw Error("upper");while(hi-lo>1n){let mid=(hi+lo)/2n;if(det(mid)<0)lo=mid;else hi=mid}if(det(lo)>=0||det(hi)<0)throw Error("det bracket");checks+=3;stronger.push({m,momentUpper:String(r),PSDlower:String(lo),PSDupper:String(hi),scale:String(b)})}
 }
}
for(let n=3;n<=40;n++){
 let reachable=new Set([1]);for(let k=0;k<=n;k++){if(reachable.has(n)!==(k>=n-1))throw Error("path");pathChecks++;let next=new Set();for(let j of reachable)for(let i=1;i<=Math.min(n,j+1);i++)next.add(i);reachable=next}
 if(n%2===1){let h=(n-1)/2;for(let j=0;j<=h;j++){let row=1;for(let i=0;i<2*h;i++)row++;if(row!==n)throw Error("wrap");pathChecks++}}
 // Negative control: allow a two-row jump and the claimed no-return window fails.
 let reach=new Set([1]);for(let k=0;k<Math.ceil((n-1)/2);k++){let next=new Set();for(let j of reach)for(let i=1;i<=Math.min(n,j+2);i++)next.add(i);reach=next}
 if(!reach.has(n)||Math.ceil((n-1)/2)>=n-1)throw Error("negative control");controls++;
}
if(stronger.length!==46)throw Error("missing strictly stronger rational bound");
const q=[1n,1n],qp=[one];for(let i=1;i<=128;i++)qp.push(mul(q,qp[i-1]));let wrapChecks=0,wrapNegative=0;
for(let m=2;m<=128;m++){let sum=zero,geo=zero;for(let j=0;j<m;j++)geo=add(geo,qp[j]);for(let d=1;d<m;d++)sum=add(sum,sc(qp[d],BigInt(m-d)));const coeff=sub(sum,mul(a,geo));if(sign(add(coeff,sc(a,BigInt(m))))!==0)throw Error("wrap coeff");wrapChecks++;let naive=sub(sum,geo);if(sign(add(naive,sc(a,BigInt(m))))===0)throw Error("negative control");wrapNegative++}
console.log(JSON.stringify({checks,pathChecks,controls,strongerCount:stronger.length,wrapChecks,wrapNegative,examples:stronger.filter(x=>[3,4,5,8,16,32,48].includes(x.m))},null,2));
