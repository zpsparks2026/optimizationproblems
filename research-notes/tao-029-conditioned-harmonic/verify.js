const assert=require('node:assert/strict');
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const a of [-1,1])for(const b of [-1,1]){const v=Array(5).fill(0);v[i]=a;v[j]=b;V.push(v);}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const den=[1n,2n],P=[new Map(),new Map()];
for(let t=-2;t<=2;t++){P[0].set(t,1n);P[1].set(t,BigInt(t));}
for(let k=1;k<6;k++){const K=BigInt(k);den[k+1]=2n*(K+3n)*den[k];P[k+1]=new Map();for(let t=-2;t<=2;t++)P[k+1].set(t,(2n*K+3n)*BigInt(t)*P[k].get(t)-2n*K*(den[k]/den[k-1])*P[k-1].get(t));}
for(let k=0;k<=6;k++)assert.equal(P[k].get(2),den[k]);
let checks=0,zero=0,terms=0,weighted=0;
function test(C,k){const d=den[k],h=BigInt(C.length-3),K=(a,b)=>P[k].get(dot(a,b));let G=0n;
for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
const a=C[i],b=C[j],R=C.filter((_,z)=>z!==i&&z!==j),p=K(a,b);
const A=R.reduce((s,x)=>s+K(a,x),0n),B=R.reduce((s,x)=>s+K(b,x),0n);
let H=0n;for(const x of R)for(const y of R)H+=K(x,y);
const D=(d*d-p*p)*H-d*(A*A+B*B)+2n*p*A*B;assert(D>=0n);if(D===0n)zero++;
let S=0n;for(let x=0;x<R.length;x++)for(let y=0;y<R.length;y++)if(x!==y){
const c=K(R[x],R[y]),u=K(a,R[x]),v=K(b,R[x]),s=K(a,R[y]),t=K(b,R[y]);
S+=2n*(d*d-p*p)*(h*c+d)-2n*h*d*(u*s+v*t)+2n*h*p*(u*t+v*s)-d*(u*u+v*v+s*s+t*t)+2n*p*(u*v+s*t);terms++;
}
assert.equal(S,2n*h*D);checks++;G+=S*BigInt(1-dot(a,b));
}
assert(G>=0n);weighted++;
}
for(let k=1;k<=6;k++){for(let n=4;n<=12;n++)for(let shift=0;shift<3;shift++)test(Array.from({length:n},(_,i)=>V[(i*7+shift*11)%40]),k);test(V,k);}
assert.equal(V.length,40);
console.log(JSON.stringify({checks,zero,terms,weighted,scope:"exact D5 transfer regression; no 43-code"}));