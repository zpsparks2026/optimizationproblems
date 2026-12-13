"use strict";
function gapAudit(){
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
function eg(a,b){if(b===0n)return[a,1n,0n];let[g,u,v]=eg(b,a%b);return[g,v,u-a/b*v]}
function mod(a,n){return (a%n+n)%n}
function pow(a,b,n){if(b<0n){let[g,u]=eg(a,n);if(g!==1n)throw Error("inverse");a=mod(u,n);b=-b}let x=1n;while(b){if(b&1n)x=x*a%n;a=a*a%n;b>>=1n}return x}
const ok=(v,s)=>{if(!v)throw Error(s)};
let c={clocks:0,signedMasks:0,physicalMasks:0,congruences:0,nonzeroNumerators:0,denominatorBounds:0,exactPowerBounds:0,gapCountBounds:0,negativeControls:0};
function clock(m,k){let M=BigInt(m),K=BigInt(k),R=2n**K-3n**M;if(R<=1n||gcd(M,K)!==1n)return;c.clocks++;let[,u,v]=eg(M,K),w=pow(2n,u,R)*pow(3n,v,R)%R;let rank=Array.from({length:m},(_,t)=>Number(mod(-K*BigInt(t),M)));ok(R*2n*(2n*M)**14n>2n**K,"toy floor");function evalF(f){return f.reduceRight((x,y)=>mod(x*w+y,R),0n)}
function inspect(f){let times=[];for(let t=0;t<m;t++)if(f[rank[t]])times.push(t);if(!times.length)return;let G=0,start=0;for(let n=0;n<times.length;n++){let next=times[(n+1)%times.length],g=(next-times[n]+m)%m||m;if(g>G){G=g;start=next}}let L=m-G,i0=rank[start],N=0n,Sprev=-1n,s=BigInt(times.length);for(let t=0;t<=L;t++){let i=rank[(start+t)%m],a=K*BigInt(t)+BigInt(i-i0);ok(a%M===0n,"clock integrality");let S=a/M;ok(S>Sprev,"clock monotonicity");Sprev=S;N+=f[i]*2n**S*3n**BigInt(L-t)}
let val=evalF(f);ok(mod(N,R)===mod(val*pow(w,-BigInt(i0),R)*pow(3n,BigInt(L),R),R),"binding");c.congruences++;ok(N!==0n&&(N&1n)===1n,"nonzero odd");c.nonzeroNumerators++;
ok(abs(N)**M<(2n*s)**M*2n**(K*BigInt(L)),"numerator bound");c.exactPowerBounds++;
let delta=R/gcd(R,val);ok(gcd(R,N)===gcd(R,val),"gcd binding");ok((delta*4n*s*(2n*M)**14n)**M>2n**(K*BigInt(G)),"denominator lower");c.denominatorBounds++;ok(BigInt(G)*s>=M,"gap average");c.gapCountBounds++;return delta}
if(m<=10){for(let n=1;n<3**m;n++){let q=n,f=[];for(let i=0;i<m;i++){f.push(BigInt(q%3===2?-1:q%3));q=Math.floor(q/3)}inspect(f);c.signedMasks++}}
else for(let n=0;n<96;n++){let f=Array(m).fill(0n);for(let t=0;t<m;t++){let a=(t*t+17*n*t+37*n+11)%127;if(a<15+n%40)f[rank[t]]=a%2?1n:-1n}if(!f.some(Boolean))f[0]=1n;inspect(f);c.signedMasks++}
let b=k-m,limit=Math.min(b-1,10);for(let n=0;n<2**limit;n++){let e=Array(m).fill(0n),f=Array(m).fill(0n);for(let i=1;i<=limit;i++)e[i]=BigInt((n>>(i-1))&1);f[0]=1n;for(let i=1;i<m;i++)f[i]=e[i-1]-e[i];let delta=inspect(f),U=0n;for(let t=0;t<m;t++){let i=rank[t],S=(K*BigInt(t)+BigInt(i))/M;U+=3n**BigInt(m-1-t)*2n**S*(1n+e[i])}ok(delta===R/gcd(R,U),"rank transfer");c.physicalMasks++}
let a=2*m-k,negative=Array(m).fill(0n);negative[0]=-4n;negative[a]=3n;ok(evalF(negative)===0n,"nonodd cancellation control");c.negativeControls++;
}
for(let m=3;m<=24;m++)for(let k=Math.ceil(1.5*m);k<=Math.floor(5*m/3);k++)clock(m,k);
for(let [m,k] of [[31,50],[47,75],[53,85],[67,107],[97,154],[101,161]])clock(m,k);
return c}
console.log(JSON.stringify(gapAudit(),null,2));
