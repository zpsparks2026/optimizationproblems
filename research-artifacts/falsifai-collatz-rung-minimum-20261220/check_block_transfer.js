// Exact author-side checks, not native falsIF.ai or kernel verification.
function checkBlockTransfer(){
  "use strict";
  const gcd=(a,b)=>{while(b!==0n){let z=a%b;a=b;b=z}return a<0n?-a:a};
  const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
  const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>F(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),pow=(a,k)=>F(a[0]**BigInt(k),a[1]**BigInt(k));
  const lt=(a,b)=>a[0]*b[1]<b[0]*a[1],le=(a,b)=>!lt(b,a),eq=(a,b)=>le(a,b)&&le(b,a);
  let assertions=0;const ok=(x,s)=>{if(!x)throw Error(s);assertions++};
  const one=F(1),two=F(2),t=F(103,1000),r=F(28,25),rm=sub(r,one),b=div(mul(t,r),rm),a=sub(one,b),d=mul(t,a),c=add(sub(one,pow(b,2)),d),e=mul(pow(b,2),r);
  const M2=add(c,e),p0=add(sub(M2,mul(e,b)),mul(t,add(c,d))),p1=mul(t,add(c,mul(F(3,2),d))),p2=div(mul(t,d),two),M3=add(p0,mul(mul(e,b),r));
  ok(lt(F(0),a)&&lt(F(0),c)&&lt(F(0),d)&&lt(F(0),p0)&&lt(F(0),p1)&&lt(F(0),p2),"positive coefficients");
  ok(le(d,mul(rm,c)),"linear domination");
  ok(le(add(p1,p2),mul(rm,p0))&&le(mul(two,p2),mul(rm,p1)),"quadratic domination");
  ok(eq(M2,F(6968013,6250000))&&eq(M3,F(97103008221n,78125000000n)),"block factors");
  ok(lt(M2,M3)&&lt(M3,pow(M2,2))&&lt(pow(M2,3),pow(M3,2)),"seam and count signs");
  const S=add(one,mul(t,r)),R=div(pow(M3,2),pow(M2,3));
  const pref=div(mul(F(2),mul(pow(S,2),pow(R,2))),mul(pow(sub(one,mul(F(3),t)),2),sub(one,t)));
  ok(lt(pref,F(8))&&lt(mul(F(3),t),one),"prefactor");
  ok(M2[0]**2450n*M3[0]**1700n*1000n**663n<3n**1951n*M2[1]**2450n*M3[1]**1700n*103n**663n,"exact entropy");
  ok(128n*1951n*1000n<999n*25n*10000n,"height margin");
  const p=F(663,10000),pmin=F(53,800);
  ok(lt(pmin,mul(p,F(999998,1000000))),"finite occupation");
  ok(2n**663n*245n**20000n<256n**20000n,"convex tangent");
  ok(2n**663n*25000n**20000n>25581n**20000n,"asymptotic factor < 97095/100000");
  ok(2n**53n*250000n**1600n>255801n**1600n,"finite factor plus 5e-6");
  const q=500000n;
  ok(1728n*(q+2n)**3n*27n*1000000n<3n**500n,"finite sparse base");
  ok(1000n*(q+3n)**3n<1001n*(q+2n)**3n&&1001n**1000n<3n*1000n**1000n,"finite sparse propagation");
  ok(6n*(q+2n)*1000000n<3n**q,"seam base");
  ok(3n**200n<2n**317n&&49n**3n<32n*16n**3n,"physical word guards");
  // Literal summation of the transfer rows, independently of closed formulas.
  const f=Array.from({length:132},(_,h)=>pow(r,h));
  const apply=(v,j)=>{let s=v[0],out=[];for(let k=1;k<v.length;k++){s=add(s,mul(t,v[k]));out.push(s)}return j===2?out:[v[0],...out]};
  const D=apply(f,1),UD=apply(D,2),UUD=apply(UD,2);
  let rowChecks=0;
  for(let h=0;h<=128;h++){
    const hh=F(h),formula2=add(add(c,mul(d,hh)),mul(e,f[h]));
    const formula3=add(add(add(p0,mul(p1,hh)),mul(p2,pow(hh,2))),mul(mul(mul(e,b),r),f[h]));
    ok(eq(UD[h],formula2)&&eq(UUD[h],formula3),"literal vs polynomial "+h);
    ok(le(D[h],f[h])&&le(UD[h],mul(M2,f[h]))&&le(UUD[h],mul(M3,f[h])),"row domination "+h);
    rowChecks+=5;
  }
  // Independent forward path recurrence, integer weights over denominator 1000^L.
  let words=0,weightChecks=0;
  function testWord(w){
    let i=0,aa=0,bb=0,eta=0,kappa=0;
    if(w[0]==="1"){eta=1;i++}
    while(i<w.length){
      let s=i;while(i<w.length&&w[i]==="2")i++;
      let k=i-s;ok(k===1||k===2,"run decomposition");
      if(i===w.length){kappa=k;break}
      ok(w[i]==="1","separator");i++;if(k===1)aa++;else bb++;
    }
    const K=[...w].filter(x=>x==="2").length,L=w.length;
    ok(K===aa+2*bb+kappa&&L===2*aa+3*bb+kappa+eta,"block counts");
    let v=[1n];
    for(const x of w){
      let z=Array(v.length+(x==="2"?1:0)).fill(0n);
      for(let h=0;h<v.length;h++)for(let k=0;k<=h+(x==="2"?1:0);k++)z[k]+=v[h]*(k===0?1000n:103n);
      v=z;
    }
    let full=F(0);for(let h=0;h<v.length;h++)full=add(full,mul(F(v[h],1000n**BigInt(L)),pow(r,h)));
    let bound=mul(mul(pow(M2,aa),pow(M3,bb)),pow(S,kappa));
    ok(le(full,bound),"forward weighted word "+w);weightChecks++;
    ok(le(F(v[0],1000n**BigInt(L)),full),"endpoint bound "+w);weightChecks++;
    words++;
    if(L<16){if(!w.endsWith("1"))testWord(w+"1");if(!w.endsWith("22"))testWord(w+"2")}
  }
  testWord("");
  return {assertions,rowChecks,words,weightChecks,M2:M2.map(String).join("/"),M3:M3.map(String).join("/"),occupation:"663/10000",finiteOccupation:"53/800"};
}
console.log(JSON.stringify(checkBlockTransfer(), null, 2));
