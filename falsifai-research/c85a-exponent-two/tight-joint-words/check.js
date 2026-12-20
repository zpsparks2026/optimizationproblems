"use strict";
function run(){
 const p=1009,mod=x=>(x%p+p)%p,pow=(x,k)=>{let y=1;for(x=mod(x);k;k>>=1,x=mod(x*x))if(k&1)y=mod(x*y);return y},inv=x=>{if(!mod(x))throw Error("gap");return pow(x,p-2)},assert=(x,m)=>{if(!x)throw Error(m)};
 const I=N=>Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>+(i===j)));
 const inverse=A=>{let N=A.length,B=I(N);for(let j=0;j<N;j++)for(let i=j+1;i<N;i++){let s=0;for(let k=j;k<i;k++)s=mod(s+A[i][k]*B[k][j]);B[i][j]=mod(-s)}return B};
 const mul=(A,B)=>{let N=A.length,C=I(N);for(let j=0;j<N;j++)for(let i=j+1;i<N;i++){let s=0;for(let k=j;k<=i;k++)s=mod(s+A[i][k]*B[k][j]);C[i][j]=s}return C};
 let out={cases:0,intertwiningEntries:0,commutationBasis:0,cutoffWords:0,cutoffNonzero:0,shortTruncationNegative:0,omitVNegative:0,nontrivialBeforeCutoff:0};
 for(let K=4;K<=12;K++)for(let L=3;L<=5;L++)for(let start=0;start<2;start++){
   let d=2*Math.floor(K/2),D=d*L,N=8*K+1,m=D+1,labels=[0],weights=[0],vEdge=Array(m).fill(0),wEdge=Array(m).fill(0);
   for(let j=0;j<L;j++){let g=labels[j*d];for(let k=1;k<=d;k++){let off=(k%2?1:-1)*2*Math.ceil(k/2);labels.push((g+off+N)%N);let w=2+3*j+5*k+start;weights.push(w);((start+j)%2===0?vEdge:wEdge)[j*d+k]=w}}
   let V=I(m),W=I(m);for(let j=0;j<L;j++){let M=(start+j)%2===0?V:W;for(let y=j*d;y<(j+1)*d;y++){let x=1;for(let z=y+1;z<=(j+1)*d;z++){x=mod(x*weights[z]*inv(labels[y]-labels[z]));M[z][y]=x}}}
   let F=mul(V,inverse(W));
   for(let y=0;y<m;y++)for(let x=y;x<m;x++){assert(mod((labels[x]-labels[y])*F[x][y]+(x>0?vEdge[x]*F[x-1][y]:0)-(y+1<m?F[x][y+1]*wEdge[y+1]:0))===0,"static intertwiner");out.intertwiningEntries++}
   function step(a,n,op,omit=false){
     let b=new Map();const add=(i,y,z)=>{if(i<0||i>=n||y<0||y>D)return;let key=i*m+y,t=mod((b.get(key)||0)+z);if(t)b.set(key,t);else b.delete(key)};
     for(const [key,value] of a){let i=Math.floor(key/m),y=key%m,z=op==="D"?mod(value*labels[y]):value;if(i<n-1)add(i+1,y,z);else for(let q=1;q<=Math.min(n,D-y);q++)if(F[y+q][y])add(n-q,y+q,-z*F[y+q][y]);if(op==="D"&&!omit&&y<D)add(i,y+1,value*vEdge[y+1])}
     return b;
   }
   const equal=(a,b)=>a.size===b.size&&[...a].every(([k,v])=>b.get(k)===v);
   for(let n of [2*d,2*d+3]){
     let omitBad=false;for(let i=0;i<n;i++)for(let y=0;y<m;y++){let a=new Map([[i*m+y,1]]);let x=step(step(a,n,"D"),n,"X"),z=step(step(a,n,"X"),n,"D");assert(equal(x,z),"commutation");out.commutationBasis++;if(!equal(step(step(a,n,"D",true),n,"X"),step(step(a,n,"X"),n,"D",true)))omitBad=true}
     if(omitBad)out.omitVNegative++;
     for(let i of [0,Math.floor(n/2),n-1])for(let y of [0,1,d,d+1])for(let pattern=0;pattern<5;pattern++){
       let a=new Map([[i*m+y,1]]),cut=n-i+2*d;
       for(let k=0;k<cut;k++){let op=pattern===0?"X":pattern===1?"D":pattern===2?(k%2?"D":"X"):pattern===3?(k%3?"D":"X"):((k*k+3*k+7)%5<2?"D":"X");a=step(a,n,op);if(k===0&&a.size)out.nontrivialBeforeCutoff++}
       out.cutoffWords++;if(a.size)out.cutoffNonzero++;assert(!a.size,"joint word cutoff");
     }
   }
   let n=K+1,a=new Map([[(n-1)*m,1]]);for(let k=0;k<D;k++)a=step(a,n,"X");if(a.get((n-1)*m+D))out.shortTruncationNegative++;
   out.cases++;
 }
 assert(out.omitVNegative>0&&out.shortTruncationNegative>0,"negative controls");
 return out;
}
console.log(JSON.stringify(run(),null,2));
