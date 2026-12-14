"use strict";
const assert=require("node:assert/strict");
let checks={constant:0,catalan:0,weighted:0,radius:0,negative:0};
for(let k=1n;k<=20n;k++){
 const T=8n*(k+1n), M=2n*(4n*k+4n)**k, d=1n+M*k, Q=4n*M*(d+1n), R=(3n*Q)**k, L=Q*d*R**(k+1n);
 for(const ok of [M<=T**(k+1n),d<=T**(k+3n),Q<=T**(2n*k+6n),3n*Q<=T**(2n*k+7n),2n*k**3n+9n*k**2n+10n*k+9n<=30n*k**3n,L<=T**(30n*k**3n),7680n<=T**4n]){assert(ok);checks.constant++;}
}
let cat=[1n];
for(let m=1;m<=64;m++){let x=0n;for(let i=0;i<m;i++)x+=cat[i]*cat[m-1-i];cat.push(x);assert(x<=4n**BigInt(m));assert(x>=cat[m-1]);checks.catalan+=2;}
for(let D=1n;D<=12n;D++)for(let W=1n;W<=20n;W++){let C=D*(W+1n);assert(D+D*W*C<=C*C);checks.catalan++;assert(D+D*W>1n);checks.negative++;}
for(let k=1n;k<=8n;k++)for(let R=2n;R<=9n;R++)for(let j=1n;j<=k;j++){
 let w=R**(j+1n);assert(w<=R*R**j);assert(R**j*R<=R**(j+1n));checks.weighted+=2;
 assert(w*R**j>R);checks.negative++;
}
for(let K=1n;K<=8n;K++)for(let L=1n;L<=12n;L++)for(let p=1n;p<=12n;p++){
 const den=8n*L*L*p,n=p**K;
 assert(2n*n*L*L<=(den-1n)*den**(K-1n));checks.radius++;
}
console.log(JSON.stringify(checks));
