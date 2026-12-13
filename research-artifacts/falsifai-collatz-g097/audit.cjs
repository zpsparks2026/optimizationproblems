function audit(){
const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
function eg(a,b){if(!b)return [a,1n,0n];let [g,u,v]=eg(b,a%b);return [g,v,u-a/b*v]}
function mod(a,n){return (a%n+n)%n}
function pow(a,b,n){if(b<0n){let [g,u]=eg(a,n);if(g!==1n)throw Error("inverse");a=mod(u,n);b=-b}let x=1n;while(b){if(b&1n)x=x*a%n;a=a*a%n;b>>=1n}return x}
const check=(v,msg)=>{if(!v)throw Error(msg)};
function det(A){A=A.map(x=>x.slice());let n=A.length,s=1n,p=1n;for(let i=0;i<n-1;i++){let j=i;while(j<n&&!A[j][i])j++;if(j===n)return 0n;if(j!==i){[A[j],A[i]]=[A[i],A[j]];s=-s}let a=A[i][i];for(let j=i+1;j<n;j++){for(let k=i+1;k<n;k++){let v=A[j][k]*a-A[j][i]*A[i][k];check(v%p===0n,"Bareiss");A[j][k]=v/p}A[j][i]=0n}p=a}return s*A[n-1][n-1]}
function res(F,B){let d=F.length-1,r=B.length-1,rows=[];for(let i=0;i<r;i++){let row=Array(d+r).fill(0n);F.forEach((v,j)=>row[i+j]=v);rows.push(row)}for(let i=0;i<d;i++){let row=Array(d+r).fill(0n);B.forEach((v,j)=>row[i+j]=v);rows.push(row)}return abs(det(rows))}
function evaluate(F,w,R){return F.reduceRight((a,c)=>mod(a*w+c,R),0n)}
function mask(d,bits){let F=Array(d+1).fill(0n);F[0]=1n;for(let i=1;i<d;i++){if((bits>>(i-1))&1){F[i]-=1n;F[i+1]+=1n}}while(F.length>1&&!F.at(-1))F.pop();return F}
function ceilLog(x){let h=0n,p=1n;while(p<x){p*=2n;h++}return h}
function short(m,k,N){let best=null;for(let t=1n;t<=N;t++){let S=(2n*k*t+m)/(2n*m),z=m*S-k*t,r=abs(z);if(!best||r<best.r)best={t,S,z,r}}return best}
let c={clockPairs:0,returnControls:0,resultantControls:0,gcdControls:0,peelingControls:0,negativeControls:0,scalarGuards:0};
for(let m=3n;m<=31n;m++)for(let k=(3n*m+1n)/2n;k<=5n*m/3n;k++){if(gcd(m,k)!==1n)continue;let R=2n**k-3n**m;if(R<=1n)continue;c.clockPairs++;let [,u,v]=eg(m,k),w=pow(2n,u,R)*pow(3n,v,R)%R;for(let N=1n;N<=6n&&N<m;N++){let {t,S,z,r}=short(m,k,N);check(r>0n&&r*(N+1n)<=m&&S>=1n&&S<=2n*t,"return");let A=z>0n?3n**t:2n**S,C=z>0n?2n**S:3n**t,B=Array(Number(r)+1).fill(0n);B[0]=-C;B[Number(r)]=A;check(evaluate(B,w,R)===0n,"binding");c.returnControls++;
for(let d=2;d<=6;d++)for(let bits=1;bits<(1<<(d-1));bits++){let F=mask(d,bits),h=ceilLog(F.reduce((s,x)=>s+abs(x),0n)),D=BigInt(F.length-1),V=res(F,B);check(V>0n&&gcd(V,6n)===1n&&V<=2n**(2n*N*D+r*h),"norm");c.resultantControls++;let g=gcd(R,evaluate(F,w,R));check(V%g===0n,"resultant divisibility");c.gcdControls++;let G=mask(5,7),gf=gcd(R,evaluate(F,w,R)*evaluate(G,w,R)),gg=gcd(R,evaluate(G,w,R));check(g*gg%gf===0n,"peel");c.peelingControls++}
check(res(B,B)===0n,"nonmonic zero negative");c.negativeControls++}}
for(let j=9n;j<=30n;j++){check(28n*(j+2n)<=2n**j,"log floor");c.scalarGuards++}
const m=2n**32768n,N=2n**4096n,M=2n**2048n;
check(N<m&&2n*N*(M-1n)*M+2048n*m*M/(N+1n)<m,"G096 peel bound");c.scalarGuards++;
check(3n**1024n<2n**2048n,"height");c.scalarGuards++;
return c}
console.log(JSON.stringify(audit(),null,2));
