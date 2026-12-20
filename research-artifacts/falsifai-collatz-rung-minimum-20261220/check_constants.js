// Exact local supplemental controls, not native or the universal proof.
const A=(x,s)=>{if(!x)throw Error(s)};
const P=(a,b)=>BigInt(a)**BigInt(b);
A(P(3,20)>P(2,31),"clock base");
A(137500000000n>P(2,37),"period floor");
A(P(381,13)<P(2,114),"phase base");
A(P(391,13)<8n*P(381,13),"phase induction");
A(17n*38n>3n*208n,"phase exponent");
A(64n*380n<P(2,37),"seam base");
A(390n<2n*380n,"seam induction");
A(4n*(224n*64n-162n*64n-224n)>224n*64n,"good fraction");
A(895n*1024n<1023n*896n,"improvement");
let bands=0,binom=0;
for(let j=38;j<=512;j++){
 const L=10*j;
 let c=1n,sum=1n;
 for(let q=1;q<=Math.floor(L/160);q++){c=c*BigInt(L-q+1)/BigInt(q);sum+=c*P(4,q);binom++}
 A(BigInt(L+1)*sum<P(2,j-3),"exact word bound "+j);
 A(P(3,L)>P(2,15*j+16),"clock "+j);
 A(P(L+1,13)<P(2,3*j),"phase "+j);
 A(64n*BigInt(L)<P(2,j-1),"seam "+j);bands++;
}
A(!(P(381,13)<P(2,111)),"phase tightened base mutant");
A(!(17n*36n>3n*208n),"exponent mutant");
console.log({bands,binomialTerms:binom,negativeControls:2,factor:"895/896",improvement:"1/896",prior:"1/1024"});
// Expected bands=475, binomialTerms=7940, negativeControls=2.
