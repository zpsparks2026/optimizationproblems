"use strict";
function signAudit(){
let c={clocks:0,allForcings:0,integralNonzero:0,integralEdges:0,mixedSignNonintegral:0,zeroNumeratorNonintegral:0};
let example=null;
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}
const ok=(x,m)=>{if(!x)throw Error(m)};
for(let m=3;m<=8;m++)for(let k=Math.ceil(1.5*m);k<=Math.floor(5*m/3);k++){
let M=BigInt(m),K=BigInt(k),R=2n**K-3n**M;if(R<=1n||gcd(M,K)!==1n)continue;c.clocks++;
let rho=i=>(i+2*m-k)%m;
for(let mask=0;mask<5**m;mask++){
let n=mask,f=[];for(let i=0;i<m;i++){f.push(BigInt(n%5-2));n=Math.floor(n/5)}if(f.every(x=>x===0n))continue;c.allForcings++;
let u=0n,i=0,S=0n;for(let t=0;t<m;t++){u+=3n**BigInt(m-1-t)*2n**S*f[i];let next=rho(i);S+=BigInt((k+next-i)/m);i=next}
let y=u,ys=[];i=0;for(let t=0;t<m;t++){ys.push(y);let next=rho(i),d=(k+next-i)/m,a=3n*y+R*f[i];ok(a%(2n**BigInt(d))===0n,"numerator recurrence");y=a/(2n**BigInt(d));i=next}ok(y===u,"cyclic return");
let integral=u%R===0n;
if(integral){ok(ys.every(x=>x>0n)||ys.every(x=>x<0n),"sign rigidity");c.integralNonzero++;for(let y of ys){ok(y%R===0n,"integer transfer");c.integralEdges++}}
else if(ys.some(x=>x>0n)&&ys.some(x=>x<0n)){c.mixedSignNonintegral++;if(!example)example={m,k,R:String(R),f:f.map(String),numerators:ys.map(String)}}
else if(ys.some(x=>x===0n))c.zeroNumeratorNonintegral++;
}}
return {c,example}}
console.log(JSON.stringify(signAudit(),null,2));
