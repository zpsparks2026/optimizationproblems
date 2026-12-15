function runChecks(){
 const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
 const Q=(x,y=0n,d=1n)=>{if(!d)throw Error("zero denom");if(d<0n){x=-x;y=-y;d=-d}let g=gcd(gcd(x,y),d);return [x/g,y/g,d/g]};
 const add=(a,b)=>Q(a[0]*b[2]+b[0]*a[2],a[1]*b[2]+b[1]*a[2],a[2]*b[2]);
 const neg=a=>Q(-a[0],-a[1],a[2]);const sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>Q(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0],a[2]*b[2]);
 const inv=a=>Q(a[0]*a[2],-a[1]*a[2],a[0]*a[0]+a[1]*a[1]);const div=(a,b)=>mul(a,inv(b));
 const conj=a=>Q(a[0],-a[1],a[2]);const abs2=a=>mul(a,conj(a));
 const eq=(a,b)=>a.every((v,i)=>v===b[i]);const le=(a,b)=>{if(a[1]||b[1])throw Error("not real");return a[0]*b[2]<=b[0]*a[2]};
 const zero=Q(0n),one=Q(1n),two=Q(2n);
 const pow=(a,n)=>{let b=one;for(let j=0;j<n;j++)b=mul(b,a);return b};
 const cheb=(x,m)=>{if(m===0)return one;let a=one,b=x;for(let i=2;i<=m;i++){let c=sub(mul(two,mul(x,b)),a);a=b;b=c}return b};
 let count={moments:0,cheb_nodes:0,cheb_identity:0,geometric_identity:0,fejer_identity:0,reciprocal_real:0,c030_rows:0,negative_controls:0};
 function ok(x){if(!x)throw Error("check failed")}
 for(let K=3;K<=15;K++)for(let f=0;f<12;f++){
  let z=[one];for(let j=1;j<=K;j++){let p=BigInt((j+f+1)*(j%2?-1:1)),q=BigInt(f+2);z.push(Q(q*q-p*p,2n*p*q,q*q+p*p))}
  let P=z.map((a,i)=>z.reduce((v,b,j)=>j===i?v:mul(v,sub(a,b)),one));
  let b=P.map(p=>div(P[0],p));let d=z.slice(1).map(a=>abs2(sub(one,a))).reduce((x,y)=>le(x,y)?x:y);
  let c=sub(one,div(d,two));const x=t=>div(add(mul(two,t),sub(one,c)),add(one,c));
  let m=Math.floor((K-1)/2), T=cheb(x(one),m);let sums=[zero,zero,zero],R=zero;
  for(let j=0;j<=K;j++){
   let tj=Q(z[j][0],0n,z[j][2]),C=cheb(x(tj),m);
   if(j){ok(le(abs2(C),one));count.cheb_nodes++;R=add(R,inv(sub(one,z[j])))}
   sums[0]=add(sums[0],mul(b[j],div(mul(pow(z[j],m),C),T)));
   let G=zero;for(let a=0;a<K;a++)G=add(G,pow(z[j],a));G=div(G,Q(BigInt(K)));
   sums[1]=add(sums[1],mul(b[j],G));
   let H=zero;for(let a=0;a<=m;a++)H=add(H,pow(z[j],a));H=div(H,Q(BigInt(m+1)));
   sums[2]=add(sums[2],mul(b[j],mul(pow(z[j],m),abs2(H))));
  }
  for(let a=0;a<K;a++){let s=zero;for(let j=0;j<=K;j++)s=add(s,mul(b[j],pow(z[j],a)));ok(eq(s,zero));count.moments++}
  for(let i=0;i<3;i++)ok(eq(sums[i],zero));
  count.cheb_identity++;count.geometric_identity++;count.fejer_identity++;
  ok(eq(Q(R[0],0n,R[2]),Q(BigInt(K),0n,2n)));count.reciprocal_real++;
  let mutated=sub(zero,mul(two,b[1]));ok(!eq(mutated,zero));count.negative_controls++;
  ok(!eq(Q(R[0],0n,R[2]),Q(BigInt(K-1),0n,2n)));count.negative_controls++;
 }
 for(let n=3;n<=500;n++){let den=4*n;for(let i=2;i<=n;i++){let a=2*n+i,c=den-a,v=a*a+c*c+(i<n?a*(c-1):0)+(i>2?(a-1)*c:0);ok(v<=den*(den-1));if(i>2&&i<n)ok(v===den*(den-1));count.c030_rows++}}
 return count
}
console.log(JSON.stringify(runChecks(),null,2));
