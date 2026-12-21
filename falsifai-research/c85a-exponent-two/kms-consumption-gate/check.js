// Exact BigInt checks for the analytical consumption gate.
let matrix=0,alpha=0,bernoulli=0,negative=0;
for(let n=8n;n<=128n;n++){
  const D=4n*n, a=3n*n-2n,b=D-a, c=b-1n;
  // squared off-diagonal comparison P >= (1-1/n) Q
  if(c*n*n < b*(n-1n)**2n || (a-1n)*n*n < a*(n-1n)**2n) throw Error("matrix");
  matrix+=2;
  if((n-2n)*(3n*n-1n)-n*c < n*n || a<c) throw Error("alpha");
  alpha+=2;
  for(let s=0n;s<n/2n;s++){
    if((n-1n)**s*n < (n-s)*n**s || 2n*(n-s)<n) throw Error("Bernoulli");
    bernoulli++;
  }
}
// n=8: unscaled constant is 33/16, below n/3.
if(3n*((8n-2n)*(3n*8n-1n)-8n*(8n+1n))>=8n*(4n*8n)) throw Error("negative control");
negative++;
console.log(JSON.stringify({matrix,alpha,bernoulli,negative}));
