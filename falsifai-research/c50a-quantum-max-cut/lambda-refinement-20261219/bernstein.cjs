'use strict';
function bernsteinCertificate(coeff){
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b){let t=a%b;a=b;b=t;}return a;}
function F(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("denominator");if(d<0n){n=-n;d=-d;}let g=gcd(n,d);return [n/g,d/g];}
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]), div=(a,b)=>F(a[0]*b[1],a[1]*b[0]), pow=(a,n)=>F(a[0]**BigInt(n),a[1]**BigInt(n)), lt=(a,b)=>a[0]*b[1]<b[0]*a[1],str=a=>a[0]+"/"+a[1];
const Z=F(0),O=F(1),lam=F(3081,50000),alpha=F(62579,100000),delta=F(1,1000000),scale=10n**15n;
function fact(n){let a=1n;for(let i=2n;i<=BigInt(n);i++)a*=i;return a;}
function choose(n,k){if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n+1-i)/BigInt(i);return a;}
function isqrt(n){if(n<2n)return n;let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){let c=(a+b)>>1n;if(c*c<=n)a=c;else b=c;}return a;}
let em=Z;for(let j=0;j<=15;j++)em=add(em,div(pow(neg(lam),j),F(fact(j))));let e0=F(em[0]*scale/em[1],scale);
let rad=mul(F(2),lam),s0=F(isqrt(rad[0]*scale*scale/rad[1]),scale);
if(lt(em,e0)||lt(rad,mul(s0,s0)))throw Error("constants");
function pa(a,b){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>add(a[i]||Z,b[i]||Z));}
function ps(a,k){return a.map(x=>mul(x,k));}
function pm(a,b){let c=Array(a.length+b.length-1).fill(Z);for(let i=0;i<a.length;i++)if(a[i][0])for(let j=0;j<b.length;j++)if(b[j][0])c[i+j]=add(c[i+j],mul(a[i],b[j]));return c;}
function pc(a,b){let c=[Z];for(let i=a.length-1;i>=0;i--)c=pa(pm(c,b),[a[i]]);while(c.length>1&&!c.at(-1)[0])c.pop();return c;}
function pe(a,x){let b=Z;for(let i=a.length-1;i>=0;i--)b=add(mul(b,x),a[i]);return b;}
let y=[Z,Z,lam],x=[F(1,3),Z,F(2,3)];
let c=ps(pc(Array.from({length:6},(_,j)=>F(1n,fact(j))),y),e0);
let sine=ps(pm([Z,O],pc([O,F(-1,2),F(5,24),F(-1,16)],y)),s0);
function low(name){let q=Array(name==="t"?21:22).fill(Z);for(const [j,v]of Object.entries(coeff[name]))q[Number(j)]=F(BigInt(v),scale);return pc(q,x);}
const U=low("u"),T=low("t"),R=low("p");
let poly=pa(pa([sub(sub(O,mul(F(2),alpha)),delta),Z,neg(mul(F(2),alpha))],pm(pm(c,c),U)),pm(pm(c,sine),pa(T,R)));while(poly.length>1&&!poly.at(-1)[0])poly.pop();let n=poly.length-1;
function shifted(a,b){let w=sub(b,a),ap=Array.from({length:n+1},(_,j)=>pow(a,j)),wp=Array.from({length:n+1},(_,j)=>pow(w,j));let A=Array(n+1).fill(Z);for(let j=0;j<=n;j++){let t=Z;for(let k=j;k<=n;k++)if(poly[k][0])t=add(t,mul(mul(poly[k],F(choose(k,j))),ap[k-j]));A[j]=mul(wp[j],t);}return A;}
function hom(A){let C=Array(n+1).fill(Z);for(let i=0;i<=n;i++){let v=Z;for(let j=0;j<=i;j++)v=add(v,mul(A[j],F(choose(n-j,i-j))));C[i]=v;}return C;}
function inverse(C){let A=Array(n+1).fill(Z);for(let j=0;j<=n;j++){let v=Z;for(let i=0;i<=j;i++)v=add(v,mul(C[i],F(((j-i)%2?-1n:1n)*choose(n-i,j-i))));A[j]=v;}return A;}
let stack=[[Z,O,0]],cells=[],bad=0,visits=0;while(stack.length){let[a,b,d]=stack.pop();visits++;let A=shifted(a,b),C=hom(A);if(C.every(v=>v[0]>0n)){let I=inverse(C);if(I.some((v,i)=>str(v)!==str(A[i])))throw Error("inverse");cells.push({a:str(a),b:str(b),depth:d,coefficients:C.map(str)});}else{bad++;if(d>=20||visits>5000)throw Error("inconclusive");let m=div(add(a,b),F(2));stack.push([m,b,d+1],[a,m,d+1]);}}
let control=pe(poly,F(0));let over=sub(control,mul(F(2),F(1,100000)));if(!(control[0]>0n&&over[0]<0n))throw Error("control");
let directChecks=0;for(let i=0;i<=32;i++){let t=F(i,32),v=add(O,add(mul(pow(pe(c,t),2),pe(U,t)),mul(mul(pe(c,t),pe(sine,t)),add(pe(T,t),pe(R,t)))));v=sub(sub(v,mul(mul(F(2),alpha),add(O,pow(t,2)))),delta);if(str(v)!==str(pe(poly,t)))throw Error("direct");directChecks++;}
return {degree:n,lambda:str(lam),alpha:str(alpha),surplus:str(delta),expLower:str(e0),sqrtLower:str(s0),visits,splitCells:bad,leafCount:cells.length,coefficientCount:cells.length*(n+1),inverseCoefficients:cells.length*(n+1),directChecks,overshootAtZeroRejected:true,powerCoefficients:poly.map(str),cells};
}
console.log(JSON.stringify(bernsteinCertificate(require('../RESULT.json').coefficientLower),null,2));
