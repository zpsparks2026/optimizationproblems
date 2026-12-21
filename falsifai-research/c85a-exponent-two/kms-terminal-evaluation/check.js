"use strict";
const fs=require("fs");
function check(inputs){
 const assert=(x,m)=>{if(!x)throw Error(m)};
 const abs=x=>x<0n?-x:x;
 const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
 const F=(a,b=0n,d=1n)=>{assert(d!==0n,"zero denominator");if(d<0n){a=-a;b=-b;d=-d}let g=gcd(gcd(a,b),d);return[a/g,b/g,d/g]};
 const zero=F(0n),one=F(1n),t=F(0n,1n);
 const add=(x,y)=>F(x[0]*y[2]+y[0]*x[2],x[1]*y[2]+y[1]*x[2],x[2]*y[2]);
 const neg=x=>F(-x[0],-x[1],x[2]), sub=(x,y)=>add(x,neg(y));
 const mul=(x,y)=>F(x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]-x[1]*y[1],x[2]*y[2]);
 const inv=x=>F((x[0]-x[1])*x[2],-x[1]*x[2],x[0]*x[0]-x[0]*x[1]-x[1]*x[1]);
 const div=(x,y)=>mul(x,inv(y));
 const sgn=x=>{let A=2n*x[0]-x[1],B=x[1];if(A===0n)return B>0n?1:B<0n?-1:0;if(B===0n||(A>0n)===(B>0n))return A>0n?1:-1;let d=A*A-5n*B*B;return d===0n?0:(d>0n?A:B)>0n?1:-1};
 const le=(x,y)=>sgn(sub(y,x))>=0,eq=(x,y)=>sgn(sub(x,y))===0;
 const pow=(a,n)=>{let r=one;for(let i=0;i<n;i++)r=mul(r,a);return r};
 const rat=(a,b)=>F(BigInt(a),0n,BigInt(b));
 const bin=(n,k)=>{let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r};
 const fmt=x=>x.map(String);
 function bracket(x){let scale=1000000n,lo=-scale,hi=scale;while(!le(F(lo,0n,scale),x))lo*=2n;while(le(F(hi,0n,scale),x))hi*=2n;while(hi-lo>1n){let m=lo+(hi-lo)/2n;if(le(F(m,0n,scale),x))lo=m;else hi=m}return [String(lo),String(hi)]}
 let checks={alpha:0,moment:0,beta:0,ratio:0,orthogonality:0,pivotBounds:0,probe:0,negative:0};
 const a=rat(3,4),t2=mul(t,t);
 assert(sgn(sub(pow(a,5),pow(t,3)))>0,"alpha >5/3");checks.alpha++;
 assert(sgn(sub(pow(t,4),pow(a,7)))>0,"alpha <7/4");checks.alpha++;
 assert(le(pow(a,2),t)&&le(rat(1,16),t2),"mass exponent 2");checks.alpha+=2;
 let M=[one],lo=one,hi=one;
 for(let m=1;m<=32;m++){
   let rhs=zero;for(let j=0;j<m;j++)rhs=add(rhs,mul(F(bin(m,j)*3n**BigInt(j)),M[j]));
   rhs=mul(t,rhs);
   const den=sub(sub(F(4n**BigInt(m)),mul(t,F(3n**BigInt(m)))),t2);
   M.push(div(rhs,den));
   // Independent binomial recurrence with the original affine factors.
   let back=zero;
   for(let j=0;j<=m;j++)back=add(back,mul(mul(t,rat(bin(m,j)*3n**BigInt(j),4n**BigInt(m))),M[j]));
   back=add(back,mul(mul(t2,rat(1,4n**BigInt(m))),M[m]));
   assert(eq(back,M[m])&&sgn(M[m])>0&&le(M[m],M[m-1]),"moment recurrence");checks.moment++;
   lo=mul(lo,rat(4*m,4*m+7));hi=mul(hi,rat(3*m,3*m+5));
   assert(le(mul(t,lo),M[m])&&le(M[m],div(hi,t)),"beta bounds");checks.beta+=2;
   if(m>=2){assert(le(sub(M[m-1],M[m]),mul(M[m-1],div(rat(11,4*(m-1)+11),t2))),"ratio");checks.ratio++}
 }
 const dot=(p,q)=>{let r=zero;for(let i=0;i<p.length;i++)for(let j=0;j<q.length;j++)r=add(r,mul(mul(p[i],q[j]),M[i+j]));return r};
 const polys=[], norms=[], pivots=[];
 for(let m=0;m<=8;m++){
   let p=Array.from({length:m+1},(_,j)=>j===m?one:zero);
   for(let j=0;j<m;j++){let v=div(dot(p,polys[j]),norms[j]);for(let i=0;i<=j;i++)p[i]=sub(p[i],mul(v,polys[j][i]))}
   let h=dot(p,p);assert(sgn(h)>0&&eq(p[m],one),"monic positive pivot");
   for(let j=0;j<m;j++){assert(eq(dot(p,polys[j]),zero),"orthogonality");checks.orthogonality++}
   if(m){assert(le(rat(1,1024n*BigInt(m)**4n*16n**BigInt(m)),h)&&le(h,rat(4,16n**BigInt(m))),"pivot bounds");checks.pivotBounds+=2;
      // Add arbitrary lower-sector terms, including a nonzero constant.
      let q=p.slice();for(let i=0;i<m;i++)q[i]=add(q[i],F(BigInt(2*i-3)));
      assert(eq(dot(q,p),h),"lower sectors annihilated");checks.probe++;
      let l1=zero;for(let i=0;i<p.length;i++)l1=add(l1,sgn(p[i])<0?neg(p[i]):p[i]);assert(le(l1,F(2n**BigInt(m))),"root coefficient l1");checks.probe++;
      let max=zero;for(let j=0;j<=m;j++){let z=Array.from({length:j+1},(_,i)=>i===j?one:zero), v=dot(q,z);if(sgn(v)<0)v=neg(v);if(le(max,v))max=v}
      assert(le(div(h,F(2n**BigInt(m))),max),"probe lower");checks.probe++;
      assert(eq(dot(p,[one]),zero)&&eq(p[m],one),"negative scalar completeness control");checks.negative++;
   }
   polys.push(p);norms.push(h);pivots.push({m,normSquared:fmt(h)});
 }
 assert(sgn(sub(a,t))>0,"reject Lebesgue cylinder mass bound");checks.negative++;
 const cases=inputs.cases.map(v=>{const [A,B,D]=v.top.map(BigInt),[a,b,d]=v.full.map(BigInt);
   const lead=F(A,B,D),K=F(a+b,2n*b,d),topTerm=mul(lead,M[v.m]),lower=sub(K,topTerm);
   assert(sgn(lead)===((v.m%2===0)?1:-1),"prior leading sign");checks.probe++;
   assert(eq(add(topTerm,lower),K),"exact split");checks.probe++;
   return{n:v.n,m:v.m,topTerm:fmt(topTerm),lowerSum:fmt(lower),actualK:fmt(K),topBracketMillionths:bracket(topTerm),lowerBracketMillionths:bracket(lower),KBracketMillionths:bracket(K)};
 });
 return{field:"(a+b*t)/d, t^2=1-t",checks,cases,pivots,scope:"same-agent exact supplemental controls; no independent or native execution; no actual K asymptotic"};
}
console.log(JSON.stringify(check(JSON.parse(fs.readFileSync(__dirname+"/inputs.json","utf8"))),null,2));
