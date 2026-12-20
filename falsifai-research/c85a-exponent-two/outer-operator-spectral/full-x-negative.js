"use strict";
function run(){
 const p=1000003n,mod=x=>(x%p+p)%p,pow=(x,k)=>{let y=1n;for(x=mod(x);k;k>>=1n,x=mod(x*x))if(k&1n)y=mod(x*y);return y},inv=x=>pow(x,p-2n),assert=(x,msg)=>{if(!x)throw Error(msg)};
 const identity=N=>Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===j?1n:0n));
 const inverse=A=>{let N=A.length,B=identity(N);for(let j=0;j<N;j++)for(let i=j+1;i<N;i++){let s=0n;for(let k=j;k<i;k++)s+=A[i][k]*B[k][j];B[i][j]=mod(-s)}return B};
 const mul=(A,B)=>{let N=A.length,C=identity(N);for(let j=0;j<N;j++)for(let i=j+1;i<N;i++){let s=0n;for(let k=j;k<=i;k++)s+=A[i][k]*B[k][j];C[i][j]=mod(s)}return C};
 let out={cases:0,coefficientChecks:0,supportChecks:0,companionPowerChecks:0,vanishingLongEndpoints:0,shortTruncationNonzero:0};
 for(let K=4;K<=16;K++)for(let L=3;L<=5;L++)for(let start=0;start<2;start++){
   let d=2*Math.floor(K/2),D=d*L,N=8*K+1,labels=[0],weights=[0n];for(let j=0;j<L;j++){let g=labels[j*d];for(let k=1;k<=d;k++){let off=(k%2?1:-1)*2*Math.ceil(k/2);labels.push((g+off+N)%N);weights.push(BigInt(2+3*j+5*k+start))}}
   let V=identity(D+1),W=identity(D+1);for(let j=0;j<L;j++){let M=(start+j)%2===0?V:W;for(let y=j*d;y<(j+1)*d;y++){let x=1n;for(let z=y+1;z<=(j+1)*d;z++){assert(labels[y]!==labels[z],"within segment gap");x=mod(x*weights[z]*inv(BigInt(labels[y]-labels[z])));M[z][y]=x}}}
   let F=mul(V,inverse(W)),G=mul(W,inverse(V)),I=mul(F,G);
   for(let y=0;y<=D;y++)for(let x=y;x<=D;x++){assert(I[x][y]===(x===y?1n:0n),"inverse");out.coefficientChecks++;if(x-y>2*d){assert(F[x][y]===0n&&G[x][y]===0n,"support");out.supportChecks++}}
   function companion(n){
     let a=Array.from({length:n},()=>Array(D+1).fill(0n));a[n-1][0]=1n;
     let seq=[1n];
     for(let k=1;k<=D;k++){
       let b=Array.from({length:n},()=>Array(D+1).fill(0n));
       // Only entries compatible with rank+outer-row progress +1 are needed.
       for(let i=0;i<n-1;i++)for(let y=0;y<=D;y++)b[i+1][y]=a[i][y];
       let y=k-1;if(y<=D&&a[n-1][y]!==0n)for(let q=1;q<=Math.min(n,D-y);q++)b[n-q][y+q]=mod(b[n-q][y+q]-a[n-1][y]*F[y+q][y]);
       a=b;seq.push(a[n-1][k]);
     }return seq;
   }
   const full=companion(2*d);for(let k=0;k<=D;k++){assert(full[k]===G[k][0],"companion coefficient");out.companionPowerChecks++}
   assert(full[D]===0n,"long cancellation");out.vanishingLongEndpoints++;
   const short=companion(K+1);if(short[D]!==0n)out.shortTruncationNonzero++;
   out.cases++;
 }
 assert(out.shortTruncationNonzero>0,"negative shorter truncation");
 return out;
}
console.log(JSON.stringify(run(),null,2));
