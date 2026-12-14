function derivativeAudit(){
const abs=x=>x<0n?-x:x;
const gcd=(x,y)=>{x=abs(x);y=abs(y);while(y){[x,y]=[y,x%y]}return x};
const Q=(n,d=1n)=>{let g=gcd(n,d);if(d<0n)g=-g;return [n/g,d/g]};
const z=Q(0n),one=Q(1n),add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);const pow=(a,n)=>{let r=one;for(let i=0;i<n;i++)r=mul(r,a);return r};
const fact=n=>{let a=1n;for(let k=2n;k<=BigInt(n);k++)a*=k;return a};
function recurrence(a,b,r){const den=add(one,neg(mul(r,r))),nx=neg(div(one,den)),xy=div(r,den);let P=new Map([["0,0",one]]);
for(const axis of [...Array(a).fill(0),...Array(b).fill(1)]){let N=new Map();const ins=(i,j,v)=>{const k=i+","+j;N.set(k,add(N.get(k)||z,v))};for(const [k,c] of P){let [i,j]=k.split(",").map(Number);if(axis===0){if(i)ins(i-1,j,mul(Q(BigInt(i)),c));ins(i+1,j,mul(nx,c));ins(i,j+1,mul(xy,c));}else{if(j)ins(i,j-1,mul(Q(BigInt(j)),c));ins(i+1,j,mul(xy,c));ins(i,j+1,mul(nx,c));}}P=N;}
let C=Array(7).fill(z);for(const [k,c] of P){const [i,j]=k.split(",").map(Number);C[i+j]=add(C[i+j],c);}return C}
function multinomial(a,b,r){const den=add(one,neg(mul(r,r))),lin=neg(div(one,add(one,r))),quad=neg(div(Q(1n,2n),den)),cross=div(r,den),P=Array(7).fill(z);for(let i=0;i<=Math.floor(a/2);i++)for(let j=0;j<=Math.floor(b/2);j++)for(let l=0;l<=Math.min(a-2*i,b-2*j);l++){const x=a-2*i-l,y=b-2*j-l;const c=mul(mul(pow(lin,x+y),pow(quad,i+j)),pow(cross,l));P[x+y]=add(P[x+y],mul(c,Q(fact(a)*fact(b),fact(x)*fact(y)*fact(i)*fact(j)*fact(l))));}return P}
let pairs=0,checks=0,parity=0;for(let ri=406;ri<=494;ri++)for(let a=0;a<=3;a++)for(let b=a;b<=3;b++){const r=Q(BigInt(ri),500n),x=recurrence(a,b,r),y=multinomial(a,b,r);pairs++;for(let k=0;k<=6;k++){if(!eq(x[k],y[k]))throw Error("coefficient mismatch "+[ri,a,b,k]);checks++;if(k%2!==(a+b)%2){if(!eq(x[k],z))throw Error("parity mismatch");parity++;}}}
const r=Q(494n,500n),p=recurrence(3,3,r),m=multinomial(3,3,r);m[0]=add(m[0],one);if(eq(m[0],p[0]))throw Error("coefficient mutation");return {radial_values:89,derivative_pairs:pairs,exact_coefficient_equalities:checks,forced_parity_zeros:parity,one_unit_mutation_rejected:true,scope:"symbolic formula and signed parity only; not the floating leaf computation"}
}
console.log(JSON.stringify(derivativeAudit(),null,2));
