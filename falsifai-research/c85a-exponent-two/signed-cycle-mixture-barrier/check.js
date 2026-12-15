// Exact supplemental tests, Node.js BigInt; no floating point.
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a}
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),le=(a,b)=>a[0]*b[1]<=b[0]*a[1];
const Z=(a,b)=>[a,b], za=(a,b)=>Z(add(a[0],b[0]),add(a[1],b[1])),zm=(a,b)=>Z(sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))),zc=a=>Z(a[0],neg(a[1])),zabs=a=>add(mul(a[0],a[0]),mul(a[1],a[1])),zi=a=>{const s=zabs(a);return Z(div(a[0],s),div(neg(a[1]),s))},z0=Z(Q(0),Q(0)),z1=Z(Q(1),Q(0));
const pow=(a,k)=>{let x=Q(1);for(let j=0;j<k;j++)x=mul(x,a);return x};
function assert(b){if(!b)throw Error("failed control")}
const norm=(x,y)=>x*x+y*y;
let identities=0,extremal=0,circle=0,nonextremal=0,derivative=0,mutation=0,mixture=0,decay=0;
for(let x=-4n;x<=4n;x++)for(let y=-4n;y<=4n;y++)for(let u=-4n;u<=4n;u++)for(let v=-4n;v<=4n;v++){
 if(x===u&&y===v)continue;
 for(const [p,q] of [[1n,16n],[1n,4n],[1n,1n],[2n,3n],[3n,2n]]){
  const A=norm(x,y),B=norm(u,v),D=norm(x-u,y-v),E=norm((p+q)*x-q*u,(p+q)*y-q*v);
  assert(E-q*(p+q)*D===p*((p+q)*A-q*B));identities++;
  if((p+q)*A>=q*B){assert(E>=q*(p+q)*D);extremal++}
  if(A>=B){assert(4n*E>=(2n*q+p)**2n*D);circle++}
  if((p+q)*A<q*B){assert(E<q*(p+q)*D);nonextremal++}
 }
}
for(let K=1;K<=48;K++){
 const k=BigInt(K),T=Q(3n*k+1n,2n);
 let S=z0;const cs=[];
 for(let j=1;j<=K;j++){const c=Z(Q(1,2),Q(k+BigInt(j),2n*k));cs.push(c);S=za(S,c)}
 const w=Z(Q(1,2),div(Q(k,2),T)),wc=zc(w);
 assert(zabs(za(za(zm(w,S),zm(wc,zc(S))),z0))[0]===0n);derivative++;
 assert(zabs(za(zm(wc,S),zm(w,zc(S))))[0]>0n);mutation++;
 assert(le(zabs(w),Q(1,2)));
 for(const [p,q] of [[1,16],[1,8],[1,4],[1,2],[1,1]]){
  const t=Q(p,q);let f=z1,g=z1;
  for(const c of cs){f=zm(f,zi(za(z1,zm(Z(t,Q(0)),c))));g=zm(g,zi(za(z1,zm(Z(t,Q(0)),zc(c)))))}
  const H=za(zm(w,f),zm(wc,g));
  const envelope=div(Q(9,4),pow(add(Q(1),div(t,Q(2))),2*K));
  assert(le(zabs(H),envelope));mixture++;
  if(le(envelope,Q(1,4))){assert(le(zabs(H),Q(1,4)));decay++}
 }
}
const result={identities,extremal,circle,nonextremal,derivative,mutation,mixture,decay};
console.log(JSON.stringify(result,null,2));
