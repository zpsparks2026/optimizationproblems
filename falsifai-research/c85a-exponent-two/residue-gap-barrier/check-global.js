function verify(){
const g=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
const q=(a,b=0n,c=1n)=>{if(!c)throw Error("zero");if(c<0n){a=-a;b=-b;c=-c}let d=g(g(a,b),c);return[a/d,b/d,c/d]};
const add=(a,b)=>q(a[0]*b[2]+b[0]*a[2],a[1]*b[2]+b[1]*a[2],a[2]*b[2]);
const neg=a=>q(-a[0],-a[1],a[2]);const sub=(a,b)=>add(a,neg(b));const mul=(a,b)=>q(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0],a[2]*b[2]);const inv=a=>q(a[0]*a[2],-a[1]*a[2],a[0]**2n+a[1]**2n);const div=(a,b)=>mul(a,inv(b));const re=a=>q(a[0],0n,a[2]);const norm=a=>q(a[0]**2n+a[1]**2n,0n,a[2]**2n);const eq=(a,b)=>a.every((v,i)=>v===b[i]);const le=(a,b)=>{if(a[1]||b[1])throw Error("not real");return a[0]*b[2]<=b[0]*a[2]};
const pow=(a,n)=>{let r=q(1n);for(let i=0;i<n;i++)r=mul(r,a);return r};const zero=q(0n),one=q(1n),two=q(2n),half=q(1n,0n,2n);
let counts={parallelogram:0,reciprocal_projection:0,extremal_polynomial_bound:0,interpolation:0,negative_controls:0,local_polygon_escape:0};
function ok(x){if(!x)throw Error("check failed")}
for(let K=3;K<=16;K++)for(let s=1;s<=14;s++){
let a=q(BigInt(s+6),BigInt(s%3),BigInt(s+7)),z=[a];
for(let j=1;j<=K;j++)z.push(q(BigInt((j%2?1:-1)*(j+s)),BigInt(j*j%13-6),BigInt(2*j+2*s+20)));
let M=z.map(norm).reduce((x,y)=>le(x,y)?y:x);let d2=z.slice(1).map(b=>norm(sub(a,b))).reduce((x,y)=>le(x,y)?x:y);
let eta=sub(M,norm(a)),P=z.map((b,i)=>z.reduce((v,c,j)=>j===i?v:mul(v,sub(b,c)),one)),sum=zero,proj=zero;
for(let j=0;j<=K;j++){
let b=z[j],p=pow(div(add(a,b),mul(two,a)),K-1);sum=add(sum,mul(div(P[0],P[j]),p));
if(!j)continue;
let gap=norm(sub(a,b)),pa=norm(add(a,b));
ok(eq(pa,sub(mul(two,add(norm(a),norm(b))),gap)));counts.parallelogram++;
let projj=re(div(a,sub(a,b)));ok(eq(projj,add(half,div(sub(norm(a),norm(b)),mul(two,gap)))));counts.reciprocal_projection++;proj=add(proj,projj);
let base=sub(add(one,div(eta,mul(two,norm(a)))),div(d2,mul(q(4n),norm(a))));
ok(le(norm(p),pow(base,K-1)));counts.extremal_polynomial_bound++;
}
ok(eq(sum,zero));counts.interpolation++;
ok(le(sub(q(BigInt(K),0n,2n),div(mul(q(BigInt(K)),eta),mul(two,d2))),proj));
ok(!eq(sub(proj,re(div(a,sub(a,z[1])))),proj));counts.negative_controls++;
}
// Local symmetric polygon is an escape from the scalar circle-center premise, not a global construction.
let z=[zero,one,q(0n,1n),q(-1n),q(0n,-1n)];
let P=z.map((a,i)=>z.reduce((v,b,j)=>i===j?v:mul(v,sub(a,b)),one));
for(let j=1;j<5;j++){ok(eq(norm(div(P[0],P[j])),q(1n,0n,16n)));counts.local_polygon_escape++}
let R=z.slice(1).reduce((v,b)=>add(v,inv(neg(b))),zero);ok(eq(R,zero));counts.local_polygon_escape++;
return counts;
}
console.log(JSON.stringify(verify(),null,2));
