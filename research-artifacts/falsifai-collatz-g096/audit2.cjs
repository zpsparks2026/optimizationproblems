"use strict";
function audit2(){
function ok(v,m){if(!v)throw Error(m)}const A=x=>x<0n?-x:x;
function det(M){let a=M.map(r=>r.slice()),n=a.length,last=1n,s=1n;for(let i=0;i<n-1;i++){let p=i;while(p<n&&a[p][i]===0n)p++;if(p===n)return 0n;if(p!==i){[a[p],a[i]]=[a[i],a[p]];s=-s}let z=a[i][i];for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++){let t=a[j][k]*z-a[j][i]*a[i][k];ok(t%last===0n,"division");a[j][k]=t/last}for(let j=i+1;j<n;j++)a[j][i]=0n;last=z}return n?s*a[n-1][n-1]:1n}
function gcd(a,b){a=A(a);b=A(b);while(b)[a,b]=[b,a%b];return a}
function mul(f,g){let h=Array(f.length+g.length-1).fill(0n);for(let i=0;i<f.length;i++)for(let j=0;j<g.length;j++)h[i+j]+=f[i]*g[j];return h}
function syl(f,g){let d=f.length-1,e=g.length-1,n=d+e,M=Array.from({length:n},()=>Array(n).fill(0n));for(let i=0;i<e;i++)for(let j=0;j<=d;j++)M[i][i+j]=f[d-j];for(let i=0;i<d;i++)for(let j=0;j<=e;j++)M[e+i][i+j]=g[e-j];return A(det(M))}
function norm(f,g){let d=f.length-1;let M=Array.from({length:d},()=>Array(d).fill(0n));for(let i=0;i<d;i++){let h=Array(i).fill(0n).concat(g);while(h.length>d){let j=h.length-1,v=h.pop();for(let k=0;k<d;k++)h[j-d+k]-=v*f[k]}for(let k=0;k<d;k++)M[k][i]=h[k]??0n}return A(det(M))}
function bin(r,a,b){let f=Array(r+1).fill(0n);f[0]=-b;f[r]=a;return f}
function fold(f,r,a,b){let h=Math.floor((f.length-1)/r),G=Array(r).fill(0n);for(let i=0;i<f.length;i++){let q=Math.floor(i/r);G[i%r]+=f[i]*b**BigInt(q)*a**BigInt(h-q)}while(G.length>1&&G.at(-1)===0n)G.pop();return G}
function eg(a,b){if(b===0n)return [a,1n,0n];let [g,u,v]=eg(b,a%b);return [g,v,u-a/b*v]}
function powmod(b,e,M){if(e<0n){let [g,u]=eg(b,M);ok(g===1n,"inverse");b=(u%M+M)%M;e=-e}let x=1n;while(e){if(e&1n)x=x*b%M;b=b*b%M;e>>=1n}return x}
let c={clockBands:0,minGapThousandths:1000000,largeReturnNorm:0,localizationControls:0,jointIdealControls:0,scalarGuards:0};
for(let t=1;t<=18;t++)for(let S=1;S<=2*t;S++){let x=1000*S,l=1584*t,u=1585*t;let d=x<l?l-x:x>u?x-u:0;ok(d>=8,"separation");c.minGapThousandths=Math.min(c.minGapThousandths,d);c.clockBands++}
for(let L of [1,2,4]){let P=Array(3*L+1).fill(0n);P[0]=1n;P[L]=-1n;P[3*L]=1n;for(let t of [1,6,18])for(let S of [1,2*t])for(let reverse of [false,true]){let A1=3n**BigInt(t),B1=2n**BigInt(S);if(reverse)[A1,B1]=[B1,A1];let r=256*L,B=bin(r,A1,B1),n=norm(P,B);ok(gcd(n,6n)===1n&&n*4n**BigInt(r)>5n**BigInt(r),"large return norm");c.largeReturnNorm++}}
for(let r=2;r<=8;r++)for(let [a,b] of [[2n,3n],[3n,4n],[4n,27n],[27n,4n]]){let P=[1n,-1n,0n,1n],B=bin(r,a,b),n=norm(P,B);ok(n===syl(P,B)&&gcd(n,6n)===1n,"unit primes");for(let Q of [[1n],[2n,-3n,1n],[1n,1n,0n,1n,1n]]){let F=fold(mul(P,Q),r,a,b);ok(syl(F,B)%n===0n,"localized");c.localizationControls++}}
for(let m=3n;m<=31n;m++)for(let k=3n*m/2n+1n;k<2n*m;k++){if(gcd(m,k)!==1n)continue;let R=2n**k-3n**m;if(R<=1n)continue;let [g,u,v]=eg(m,k);ok(g===1n,"Bezout");let w=powmod(2n,u,R)*powmod(3n,v,R)%R;ok(powmod(w,m,R)===2n%R&&powmod(w,k,R)===3n%R&&3n*powmod(w,2n*m-k,R)%R===4n%R&&2n*powmod(w,k-m,R)%R===3n%R,"joint relations");c.jointIdealControls++}
let M=2n**2048n,j=32768n;for(let v of [5n**10n>8n*4n**10n,3n*1024n*8n>2n*10n*1000n,5n**256n>2n**76n*4n**256n,3n**18n<2n**36n,2n**j>125n*256n*2n**2046n,2n**j>32n*M*(17n+15n*(j+1n)),435618000n*32n>13n*10n**9n]){ok(v,"scalar");c.scalarGuards++}
return c;
}
console.log(JSON.stringify(audit2(),null,2));
