'use strict';
function audit(){
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a}, F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return[a/g,b/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>F(a[0]**BigInt(n),a[1]**BigInt(n)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],le=(a,b)=>!lt(b,a),eq=(a,b)=>le(a,b)&&le(b,a),sum=xs=>xs.reduce(add,F(0)),abs=a=>a[0]<0n?[-a[0],a[1]]:a;
let checks=0;const A=(b,msg)=>{checks++;if(!b)throw Error(msg)};
function logs(q){const z=F(1,q);let s=F(0);for(let i=0;i<80;i++)s=add(s,div(mul(F(2),pow(z,2*i+1)),F(2*i+1)));return[s,add(s,div(mul(F(2),pow(z,161)),mul(F(161),sub(F(1),pow(z,2)))))]}
const [l2,u2]=logs(3),[l3,u3]=logs(2),lo=div(l3,u2),hi=div(u3,l2),L=F(103768467013n,65470613321n),U=F(10439860591n,6586818670n),floor=2n**71n;
A(lt(L,lo)&&lt(hi,U),"Farey endpoints");A(U[0]*L[1]-L[0]*U[1]===1n,"det");A(L[1]+U[1]>2n**36n,"denominator cutoff");A(lt(F(1,2n**72n),sub(U,hi)),"small n separation");A(lt(F(693,1000),l2)&&lt(u2,F(1)),"ln2 guards");
const beta=F(46057,100000);let term=F(1),exp=term;for(let i=1;i<=8;i++){term=div(mul(term,beta),F(i));exp=add(exp,term)}
A(lt(add(hi,div(F(1,3n*floor),l2)),exp),"Rhin clock ratio");A(lt(mul(F(133,10),beta),mul(F(9),l2)),"effective height");
const t=F(1,50),r=F(26,25),p=F(41,2500),p0=F(327,20000),b=div(mul(t,r),sub(r,F(1))),a=sub(F(1),b),d=mul(t,a),c=add(sub(F(1),pow(b,2)),d),e=mul(pow(b,2),r),P0=add(sub(add(c,e),mul(e,b)),mul(t,add(c,d))),P1=mul(t,add(c,mul(F(3,2),d))),P2=mul(F(1,2),mul(t,d)),M2=add(c,e),M3=add(P0,mul(mul(e,b),r)),S=add(F(1),mul(t,r));
A([a,b,c,d,e,P0,P1,P2].every(x=>lt(F(0),x))&&lt(b,F(1)),"positive coeff");A(le(d,mul(sub(r,F(1)),c)),"linear induction");A(le(add(P1,P2),mul(sub(r,F(1)),P0)),"quadratic first");A(le(mul(F(2),P2),mul(sub(r,F(1)),P1)),"quadratic second");A(lt(M2,M3)&&lt(M3,pow(M2,2))&&lt(pow(M2,3),pow(M3,2)),"block order");A(lt(F(1),M2)&&lt(F(1),S),"positive logs");
const pref=div(mul(mul(F(2),pow(S,2)),pow(div(pow(M3,2),pow(M2,3)),2)),mul(pow(sub(F(1),mul(F(3),t)),2),sub(F(1),t)));
A(lt(pref,F(8)),"prefactor");A(lt(mul(mul(pow(M2,1225),pow(M3,850)),F(50n**82n)),F(3n**346n)),"entropy");
A(3n**200n<2n**317n&&49n**3n<32n*16n**3n,"increment restrictions");
A(lt(mul(F(143,10),F(173,2500)),F(99,100)),"exponent");A(lt(mul(add(F(143,10),F(9)),F(173,2500)),F(2)),"constant");A(256n<3n**6n,"height coefficient");A(3n**5000n<2n**8192n,"tail begins");A(27000n*5002n**3n*1000000n<3n**48n,"tail base");A(1000n*5003n**3n<1001n*5002n**3n&&1001n**100n<3n*1000n**100n,"tail induction");A(15n*5002n<3n**5000n,"window size");A(5003n<3n*5002n,"window induction");A(lt(p0,mul(p,F(999999,1000000))),"incidence");
const P=16785921n,Q=10590737n,approx=F(P,Q),err=F(1,Q*Q),eps=add(F(3,Q),F(Q,floor));A(gcd(P,Q)===1n&&lt(abs(sub(lo,approx)),err)&&lt(abs(sub(hi,approx)),err),"phase approximation");A(lt(eps,F(1,1000000)),"phase bound");
const loss=mul(F(5,16),p0),ratio=mul(add(F(1),F(1,3n*floor)),sub(F(1),mul(F(1386,1000),sub(loss,F(1,1000000)))));
A(lt(ratio,F(993,1000)),"mechanical ratio");A(lt(F(957,1000),F(993,1000))&&lt(F(993,1000),F(995661,1000000)),"all period comparator");A(lt(F(1,100),p0),"occupation comparator");
let rows=0;
const D=(g,h)=>add(g(0),mul(t,sum(Array.from({length:h},(_,i)=>g(i+1))))),V=(g,h)=>D(g,h+1),f=h=>pow(r,h);
for(let h=0;h<=32;h++){const df=D(f,h),uf=V(f,h),ud=V(k=>D(f,k),h),uud=V(k=>V(j=>D(f,j),k),h);
A(eq(df,add(a,mul(b,f(h)))),"D literal");A(eq(ud,add(add(c,mul(d,F(h))),mul(e,f(h)))),"UD literal");A(eq(uud,add(sum([P0,mul(P1,F(h)),mul(P2,F(h*h))]),mul(mul(e,b),f(h+1)))),"UUD literal");A(le(df,f(h))&&le(uf,mul(S,f(h)))&&le(ud,mul(M2,f(h)))&&le(uud,mul(M3,f(h))),"literal bound");rows++}
const fmt=x=>x[0]+"/"+x[1];return {checks,rows,M2:fmt(M2),M3:fmt(M3),p:fmt(p),p0:fmt(p0),ratio:fmt(ratio),pref:fmt(pref)}
}
console.log(JSON.stringify(audit(),null,2));
