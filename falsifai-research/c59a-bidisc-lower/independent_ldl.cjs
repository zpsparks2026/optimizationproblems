function sha256ascii(s){
 const K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2];
 let H=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19],W=new Int32Array(64);
 const rot=(x,n)=>(x>>>n)|(x<<(32-n)); let len=s.length, total=Math.ceil((len+9)/64)*64, bits=BigInt(len)*8n;
 function byte(i){if(i<len){let x=s.charCodeAt(i);if(x>127)throw Error("nonASCII");return x;}if(i===len)return 128;if(i>=total-8)return Number((bits>>BigInt(8*(total-1-i)))&255n);return 0}
 for(let p=0;p<total;p+=64){for(let j=0;j<16;j++){let q=p+4*j;W[j]=(byte(q)<<24)|(byte(q+1)<<16)|(byte(q+2)<<8)|byte(q+3)}for(let j=16;j<64;j++){let x=W[j-15],y=W[j-2];W[j]=(W[j-16]+(rot(x,7)^rot(x,18)^(x>>>3))+W[j-7]+(rot(y,17)^rot(y,19)^(y>>>10)))|0}let[a,b,c,d,e,f,g,h]=H;for(let j=0;j<64;j++){let t=(h+(rot(e,6)^rot(e,11)^rot(e,25))+((e&f)^(~e&g))+K[j]+W[j])|0,u=((rot(a,2)^rot(a,13)^rot(a,22))+((a&b)^(a&c)^(b&c)))|0;h=g;g=f;f=e;e=(d+t)|0;d=c;c=b;b=a;a=(t+u)|0}H=H.map((x,i)=>(x+[a,b,c,d,e,f,g,h][i])|0)}
 return H.map(x=>(x>>>0).toString(16).padStart(8,"0")).join("")
}
function setup(raw,bits=256){
 const expected="14c7022055fd112a59956d3bcee7db0478631e3667b594b3d3105ffbcc2b27c4";
 function req(x,m){if(!x)throw Error(m)}
 req(sha256ascii("abc")==="ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad","hash selftest");const hash=sha256ascii(raw);req(hash===expected,"hash mismatch "+hash);
 const d=JSON.parse(raw),K=d.K,den=BigInt(d.scale),[rp,rq]=d.r.split("/").map(BigInt),[bp,bq]=d.B.split("/").map(BigInt);
 req(K===10&&den===2n**48n&&rp===4192n&&rq===13843n&&bp===140734806867031n&&bq===140737488355328n&&d.tail==="newman","header");
 const I=[];for(let n=0;n<=K;n++)for(let i=n;i>=0;i--)I.push([i,n-i]);const N=I.length,index=(a,b)=>I.findIndex(([x,y])=>x===a&&y===b),perm=I.map(([a,b])=>index(b,a)),up=I.map(([a,b])=>index(a+1,b));
 function shape(A){req(Array.isArray(A)&&A.length===N&&A.every(row=>Array.isArray(row)&&row.length===N&&row.every(Number.isSafeInteger)),"bad integer matrix")}
 function symmetric(A){for(let i=0;i<N;i++)for(let j=0;j<i;j++)req(A[i][j]===A[j][i],"asymmetric")}
 function swapped(A,B){for(let i=0;i<N;i++)for(let j=0;j<N;j++)req(A[i][j]===B[perm[i]][perm[j]],"swap mismatch")}
 req(d.Z.length===N-3&&["P","Q"].every(k=>d[k].length===2&&d[k].every(a=>a.length===N-3)),"count");
 shape(d.Z0);symmetric(d.Z0);swapped(d.Z0,d.Z0);req(d.Z0[0].every(x=>x===0)&&d.Z0.every(row=>row[0]===0),"Z0 reserved");
 for(let m=3;m<N;m++){let z=d.Z[m-3];shape(z);req(z[0].every(x=>x===0)&&z.every((row,i)=>row[0]===(i===m?Number(den/2n):0)),"Z border");swapped(z,d.Z[perm[m]-3]);for(let k of ["P","Q"]){for(let a=0;a<2;a++){shape(d[k][a][m-3]);symmetric(d[k][a][m-3]);swapped(d[k][a][m-3],d[k][1-a][perm[m]-3])}}}
 const G=1n<<BigInt(bits),fac=G/den;req(fac*den===G,"grid");const abs=x=>x<0n?-x:x,ceil=(x,y)=>(x+y-1n)/y;
 function interval(n,q){let a=n/q;return [a,n%q===0n?0n:1n]}
 function positive(M,R,n){
 let min=null,maxErr=0n;
 for(let k=0;k<n;k++){
   let p=M[k*n+k],e=R[k*n+k],lo=p-e;req(lo>0n,`nonpositive pivot ${k} lower=${lo}`);
   if(min===null||lo<min)min=lo;if(e>maxErr)maxErr=e;
   for(let i=k+1;i<n;i++){let a=M[k*n+i],f=R[k*n+i],af=abs(a);for(let j=i;j<n;j++){let b=M[k*n+j],g=R[k*n+j],ab=a*b,q=ab/p;let er=ceil(abs(ab-q*p)+af*g+abs(b)*f+f*g+abs(q)*e,lo);let ix=i*n+j;M[ix]-=q;R[ix]+=er;}}
 }
 return {dimension:n,minimum_pivot_lower_grid:min.toString(),maximum_pivot_error_grid:maxErr.toString()}
 }
 function cube(m){
 let n=2*N,M=Array(n*n).fill(0n),R=Array(n*n).fill(0n),z=d.Z[m-3],p=d.P[0][m-3],q=d.Q[0][m-3],deg=I[m][0]+I[m][1],rn=rp**BigInt(deg),rd=rq**BigInt(deg);
 for(let i=0;i<N;i++){for(let j=i;j<N;j++){M[i*n+j]=BigInt(p[i][j])*fac;M[(i+N)*n+j+N]=BigInt(q[i][j])*fac}for(let j=0;j<N;j++){let diff=(up[i]>=0&&up[j]>=0?BigInt(z[up[i]][up[j]]):0n)-BigInt(z[i][j]);let [v,e]=interval(diff*fac*rn,rd);M[i*n+j+N]=v;R[i*n+j+N]=e}}
 return {m,monomial:I[m],...positive(M,R,n)}
 }
 function main(){
 let M=Array(N*N).fill(0n),R=Array(N*N).fill(0n);
 function z(i,j){if(i===0&&j===0)return interval(-bp*G,2n*bq);if((i===0&&(j===1||j===2))||(j===0&&(i===1||i===2)))return interval(rp*G,2n*rq);return [BigInt(d.Z0[i][j])*fac,0n]}
 for(let i=0;i<N;i++)for(let j=i;j<N;j++){let [a,e]=up[i]>=0&&up[j]>=0?z(up[i],up[j]):[0n,0n], [b,f]=z(i,j),cost=0n;for(let m=0;m<N-3;m++)cost+=BigInt(d.P[0][m][i][j])+BigInt(d.Q[0][m][i][j]);M[i*N+j]=a-b-cost*fac;R[i*N+j]=e+f}
 return positive(M,R,N)
 }
 return {hash,N,bits,structural:"all source matrices integer/shape, reserved borders, symmetry and both-axis swap congruence checked",cube,main}
}
if(require.main===module){const fs=require("node:fs");const v=setup(fs.readFileSync(process.argv[2],"utf8"));let a=[];for(let m=3;m<v.N;m++)a.push(v.cube(m));console.log(JSON.stringify({hash:v.hash,bits:v.bits,structural:v.structural,cubes:a,main:v.main()},null,2))}
