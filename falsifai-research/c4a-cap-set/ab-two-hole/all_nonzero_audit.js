// Independently authored exact checker; no third-party code/data.
// Run: node all_nonzero_audit.js
const assert = require("node:assert/strict");
const Q = 1n << 128n;
const A = 288788n, B = 1000000n;
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
function rank(cols) {
  const piv = [];
  let r=0;
  for(let x of cols) {
    while(x) {
      const j=31-Math.clz32(x);
      if(piv[j]) x ^= piv[j]; else {piv[j]=x;r++;break;}
    }
  }
  return r;
}
function checkSmall(n,k) {
  let total=0n, good=0n;
  const mask=(1<<k)-1;
  function visit(cs) {
    if(cs.length===k){total++;if(rank(cs.map(x=>x&mask))===k)good++;return;}
    for(let v=1;v<(1<<n);v++)if(rank([...cs,v])===cs.length+1)visit([...cs,v]);
  }
  visit([]);
  let g=1n,t=1n;
  for(let j=0;j<k;j++){g*=((1n<<BigInt(k))-(1n<<BigInt(j)))*(1n<<BigInt(n-k));t*=(1n<<BigInt(n))-(1n<<BigInt(j));}
  assert.equal(total,t);assert.equal(good,g);
  assert.equal(good*t,g*total);
  return {n,k,total:total.toString(),good:good.toString()};
}
const small=[];
for(let n=1;n<=5;n++)for(let k=0;k<=Math.min(3,n);k++)small.push(checkSmall(n,k));
small.push(checkSmall(6,3));
function ceilDiv(a,b){return (a+b-1n)/b;}
const lo=[Q],hi=[Q];
for(let i=1;i<=641;i++){
  const d=1n<<BigInt(i);
  lo.push(lo[i-1]*(d-1n)/d);
  hi.push(ceilDiv(hi[i-1]*(d-1n),d));
  assert(lo[i]<=hi[i]&&hi[i]<=Q);
}
function bound(n,exclude=2) {
  let choose=1n, lower=0n, upper=0n;
  for(let k=0;k<=n;k++){
    if(k>exclude && k<n-exclude) {
      const a=lo[k]*lo[n-k]/hi[n], b=ceilDiv(hi[k]*hi[n-k],lo[n]);
      assert(a<=b&&a<=Q);
      lower+=choose*a;upper+=choose*b;
    }
    if(k<n){assert.equal(choose*BigInt(n-k)%BigInt(k+1),0n);choose=choose*BigInt(n-k)/BigInt(k+1);}
  }
  const denom=Q*(1n<<BigInt(n));
  return {n,lower,upper,denom};
}
const rows=[];
for(let n of [144,182,183,252,641]){
  const {lower,upper,denom}=bound(n);
  assert(lower*B>A*denom);
  assert(upper*100000000n<28878810n*denom);
  rows.push({n,lowerFloor18:(lower*10n**18n/denom).toString(),upperCeil18:ceilDiv(upper*10n**18n,denom).toString()});
  const bad=bound(n,Math.floor(n/2));
  assert.equal(bad.upper,0n);
  assert(upper*1000000n<288789n*denom);
}
// Finite elementary uniform product lower bound for all n >= 144:
let p=1n,d=1n;
for(let j=1;j<=30;j++){const q=1n<<BigInt(j);p*=q-1n;d*=q;}
p*=((1n<<30n)-1n);d*=1n<<30n;
// Central layer probability: <= 2(1+n+n^2)/2^n < 1e-8, decreases for n>=1.
assert(2n*(1n+144n+144n**2n)*100000000n < (1n<<144n));
assert(p*99999999n*B>A*d*100000000n);
const uniformFloor18=(p*99999999n*10n**18n/(d*100000000n)).toString();
console.log(JSON.stringify({small,rows,uniformFloor18,controls:{excludedAll:5,overstatedRate288789:5}},null,2));
