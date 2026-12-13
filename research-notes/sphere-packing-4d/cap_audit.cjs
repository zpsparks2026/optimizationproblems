"use strict";
// Exact cap enclosures: positive binomial series, rational arithmetic throughout.
function capAudit(){
 const g=(a,b)=>{a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a||1n};
 const Q=(n,d=1n)=>{if(Array.isArray(n))return n;if(typeof n==="string"&&n.includes("/"))[n,d]=n.split("/");n=BigInt(n);d=BigInt(d);if(d<=0n)throw Error("den");let a=g(n,d);return[n/a,d/a]};
 const add=(a,b)=>{a=Q(a);b=Q(b);return Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1])},neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(Q(b))),mul=(a,b)=>{a=Q(a);b=Q(b);return Q(a[0]*b[0],a[1]*b[1])},div=(a,b)=>{a=Q(a);b=Q(b);if(b[0]<=0n)throw Error("positive divisor");return Q(a[0]*b[1],a[1]*b[0])},cmp=(a,b)=>{a=Q(a);b=Q(b);let n=a[0]*b[1]-b[0]*a[1];return n<0n?-1:n>0n?1:0},pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n)),str=a=>a.join("/");
 const root=n=>{if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}};
 const sqrt=a=>{let D=10n**50n,k=root(a[0]*D*D/a[1]);return[Q(k,D),Q(k+1n,D)]};
 const atan=a=>{let s=Q(0);for(let k=0;k<40;k++)s=add(s,mul(Q(k%2?-1:1,2*k+1),pow(a,2*k+1)));return[s,add(s,mul(Q(1,81),pow(a,81)))]};
 let A=atan(Q(1,5)),B=atan(Q(1,239)),pi=[sub(mul(Q(16),A[0]),mul(Q(4),B[1])),sub(mul(Q(16),A[1]),mul(Q(4),B[0]))];
 function cap(d){d=Q(d);let z=sub(Q(1),div(mul(d,d),Q(6)));if(cmp(z,Q(0))<=0)return[Q(0),Q(0)];if(cmp(z,Q(1,3))>0)throw Error("radial domain");let c=Q(1),s=Q(0);for(let k=0;k<60;k++){s=add(s,div(mul(c,pow(z,k+2)),Q(2*k+5,2)));c=mul(c,Q(2*k+1,2*k+2))}
  let tail=div(div(mul(c,pow(z,62)),Q(125,2)),sub(Q(1),z));let rt=sqrt(z);return [mul(Q(3,2),mul(pi[0],mul(rt[0],s))),mul(Q(3,2),mul(pi[1],mul(rt[1],add(s,tail))))];
 }
 let a=cap(Q(2)),b=cap(Q(22403,10000)),c=cap(Q(23,10)),d=cap(Q(5751,2500));let rows=[],checks=0,controls=0;
 const ck=(x,m)=>{if(!x)throw Error(m);checks++};
 ck(cmp(pi[0],Q("314159265358979323846/100000000000000000000"))>0,"Machin pi lower");
 for(const [name,lo,hi,target] of [["23*S(2)",mul(Q(23),a[0]),mul(Q(23),a[1]),Q("3197/1000")],["S(2.2403)",b[0],b[1],Q("217/10000")],["S(2.30)",c[0],c[1],Q("5471880213640047/576460752303423488")],["S(2.30)-S(2.3004)",sub(c[0],d[1]),sub(c[1],d[0]),Q("484659/7812500000")]]){
  let lower=name.includes("-S");ck(lower?cmp(lo,target)>0:cmp(hi,target)<0,"cap "+name);let control=lower?add(hi,Q(1,10**9)):sub(lo,Q(1,10**9));if(lower?cmp(control,hi)<=0:cmp(control,lo)>=0)throw Error("bad control");controls++;
  // Outward 10^-18 displayed enclosures only; exact verification used above.
  let D=10n**18n;rows.push({name,lower_floor18:(lo[0]*D/lo[1]).toString(),upper_ceil18:((hi[0]*D+hi[1]-1n)/hi[1]).toString(),target:str(target),direction:lower?">":"<"});
 }
 return{checks,controls,rows,scope:"exact independently reconstructed elementary cap and pi constants"};
}
if(typeof module!=="undefined")module.exports=capAudit;
