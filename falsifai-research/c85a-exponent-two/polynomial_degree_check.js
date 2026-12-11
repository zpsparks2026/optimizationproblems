function run(){
let scalar=0,formal=0,negative=0;
function ck(x,msg){if(!x)throw Error(msg);scalar++}
function neg(x,msg){if(x)throw Error("negative accepted "+msg);negative++}
for(let i=3;i<=1000;i++){let n=BigInt(i),r=100n*n+1n,d=100n*n;
ck(r*r*40n*n<=d*d*(40n*n+1n),"rho square");
ck(r*r*r<=2n*d*d*d,"rho cube");
ck((40n*n+1n)*(8n*n-1n)*10n*n<=40n*n*8n*n*(10n*n-1n),"linear disk");
ck(2400n*10n<=4096n*24n,"nonlast margin");
ck(23n*2n*n*4096n+ n*4096n + 9n*4096n/8n + 4800n<=48n*n*4096n,"last margin");
ck(196n*20n<=4096n,"disk lip");
ck(130n*8n<=4096n,"unit disk lip 32n");
ck(2400n*n<=(1n<<(n+12n)),"tail");
ck(64n*n+1n<=65n*n,"first residual");
ck(128n+2n*n<=128n*n,"combined residual");
ck(49152n*n*n+258n*n<=50000n*n*n,"product");
ck(100n*n*(2n*n+20n)+2n*n<=1000n*n*n,"degree quadratic");
}
neg(2400n<=2048n,"too-small tail constant");
neg(196n*25n<=4096n,"too-strong disk contraction");
neg(2400n*3n<=(1n<<(3n+8n)),"too-short truncation");
neg(49152n*9n+258n*3n<=49000n*9n,"too-small product");
function gcd(a,b){a=a<0n?-a:a;while(b){let c=a%b;a=b;b=c}return a}
function Q(a,b=1n){if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
function addq(a,b){return Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1])}
function mulq(a,b){return Q(a[0]*b[0],a[1]*b[1])}
const Z=()=>new Map();
function put(p,k,q){let v=addq(p.get(k)||[0n,1n],q);if(v[0])p.set(k,v);else p.delete(k)}
function mon(a="",b="",v=Q(1n)){let p=Z();put(p,a+"|"+b,v);return p}
function add(...ps){let r=Z();for(let p of ps)for(let [k,v]of p)put(r,k,v);return r}
function sc(p,c){let r=Z();for(let [k,v]of p)put(r,k,mulq(v,c));return r}
function mul(p,q){let r=Z();for(let [k,v]of p)for(let [l,w]of q){let[a,b]=k.split("|"),[c,d]=l.split("|");let s=null;if(c.startsWith(b))s=a+c.slice(b.length)+"|"+d;else if(b.startsWith(c))s=a+"|"+d+b.slice(c.length);if(s!==null)put(r,s,mulq(v,w))}return r}
function eq(p,q){return add(p,sc(q,Q(-1n))).size===0}
const u=mon("u"),v=mon("v"),us=mon("","u"),vs=mon("","v");
const comm=(p,q)=>add(mul(p,q),sc(mul(q,p),Q(-1n)));
function maxdeg(p){let d=0;for(let k of p.keys())d=Math.max(d,k.length-1);return d}
for(let n of [3,4,5]){let N=BigInt(n),h=4n*N,delta=Q(1n,4096n*N*N),K=6;
const A=i=>Q(2n*N+BigInt(i),h),C=i=>i===n?Q(0n):Q(2n*N-BigInt(i+1),h);
const zero=()=>Array.from({length:n+2},Z);
const src=zero();src[n]=mon("","",Q(N));
const L=x=>{let r=zero();for(let i=1;i<=n;i++)r[i]=add(sc(mul(x[i],vs),mulq(Q(-1n),A(i))),sc(mul(x[i+1],us),mulq(Q(-1n),C(i))));return r};
const E=x=>{let r=zero();for(let i=2;i<=n;i++)r[i]=add(sc(mul(mul(v,x[i]),vs),A(i)),sc(mul(mul(v,x[i+1]),us),C(i)),sc(mul(mul(u,x[i-1]),vs),A(i-1)),sc(mul(mul(u,x[i]),us),C(i-1)));return r};
const T=b=>{let r=zero();for(let i=2;i<=n;i++)r[i]=add(comm(v,b[i]),comm(u,b[i-1]));return r};
const coeff=[src];const get=(p,j)=>j<0||j>=p.length?zero():p[j];
function step(p,j,mut=false){if(j===0)return src;let r=E(get(p,j-2)),lin=L(get(p,j-1));for(let i=2;i<=n;i++)r[i]=add(r[i],sc(lin[i+1],mulq(delta,Q(-BigInt(i)))));for(let a=0;a<=j-(mut?2:3);a++){let b=j-(mut?2:3)-a,la=L(get(p,a)),lb=L(get(p,b));for(let i=2;i<=n;i++)r[i]=add(r[i],sc(mul(la[i],comm(u,lb[n])),mulq(delta,Q(-1n))))}return r}
for(let j=1;j<=K;j++)coeff.push(step(coeff,j));
let pic=Array.from({length:K+1},zero);
for(let it=0;it<=K+1;it++){let next=Array.from({length:K+1},(_,j)=>step(pic,j));for(let j=0;j<=Math.min(it,K);j++)for(let i=2;i<=n;i++){if(!eq(next[j][i],coeff[j][i]))throw Error("coefficient stabilization");formal++}pic=next}
let mutationFound=false;
for(let j=0;j<=K;j++){let ex=E(coeff[j]),tl=T(L(coeff[j])),p=step(coeff,j),bad=step(coeff,j,true);for(let i=2;i<=n;i++){if(!eq(tl[i],add(coeff[j][i],sc(ex[i],Q(-1n)))))throw Error("TL");formal++;if(!eq(p[i],coeff[j][i]))throw Error("residual coeff");formal++;if(maxdeg(coeff[j][i])>j)throw Error("degree");formal++;if(!eq(bad[i],coeff[j][i]))mutationFound=true}}
if(!mutationFound)throw Error("wrong nonlinear degree survived");negative++;
}
return {scalar,formal,negative,scope:"exact BigInt rational scalar checks n=3..1000, formal nonexhaustive two-isometry words n=3,4,5, degrees 0..6; not full universal/kernel/native validation"};
}
console.log(JSON.stringify(run(),null,2));
