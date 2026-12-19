'use strict';
function independent(coeff){
const Q=10n**36n,B=10n**15n,L=3081n,D=50000n,A=62579n,M=100000n;
const floor=(a,b)=>{if(a<0n||b<=0n)throw Error("sign");return a/b;};
const ceil=(a,b)=>floor(a+b-1n,b);
const mul=(a,b)=>floor(a*b,Q);
const upperMul=(a,b)=>ceil(a*b,Q);
function Taylor(n,d,k){if(n<0n||n>d)throw Error("range");let v=1n,w=1n,p=1n;for(let j=1n;j<=BigInt(k);j++){p*=-n;v=v*d*j+p;w*=d*j;}return [v,w];}
function E(n,d,upper=false){const [v,w]=Taylor(n,d,upper?16:15);return upper?ceil(v*Q,w):floor(v*Q,w);}
function P(name,n,d,upper=false){let terms=Object.entries(coeff[name]).map(([j,c])=>[BigInt(j),BigInt(c)]);let degree=BigInt(name==="t"?20:21);let total=0n;for(const [j,c] of terms){if(c<0n||j>degree)throw Error("coeff");total+=c*n**j*d**(degree-j);}let denominator=B*d**degree;return upper?ceil(total*Q,denominator):floor(total*Q,denominator);}
function root(v){if(v<0n)throw Error("radicand");let a=0n,b=Q+1n;while(b-a>1n){let m=(a+b)/2n;if(m*m<=v)a=m;else b=m;}if(!(a*a<=v&&v<(a+1n)*(a+1n)))throw Error("isqrt");return a;}
function value(n,d,upper=false,lambda=L){let z=3n*n-d,k=2n*d;let c=E(lambda*(k-z),D*k,upper),e=E(2n*lambda*z,D*k,!upper);let s=root(Q*(Q-e));if(upper&&s*s<Q*(Q-e))s++;let f=upper?upperMul:mul;return Q+f(f(c,c),P("u",n,d,upper))+f(f(c,s),P("t",n,d,upper)+P("p",n,d,upper));}
let stack=[[4n,6n,12n,0],[6n,9n,12n,0],[9n,12n,12n,0]],leaves=0,visits=0,depth=0,min=Q;
while(stack.length){let[a,b,d,k]=stack.pop();visits++;let m=value(a,d)*M*d-A*Q*(d+3n*b);if(m>=0n){leaves++;depth=Math.max(depth,k);let x=floor(m,M*d);if(x<min)min=x;}else{if(k>=40||visits>2000000)throw Error("coverage");stack.push([a+b,2n*b,2n*d,k+1],[2n*a,a+b,2n*d,k+1]);}}
let c=E(2n*L,D),p=P("u",1n,3n),f=BigInt(coeff.u[1]);let mid=M*(Q+mul(c,p))-2n*A*Q;
let low0=M*(Q+c)-2n*A*Q;
let low1=5n*M*B*(Q+c)+2n*M*c*f-16n*A*Q*B;
let pos0=M*c-A*Q,pos1=3n*c-Q;
let derivative=2n*D*M+3n*L*M-6n*D*A;
let coeffsum=Object.values(coeff.u).reduce((a,b)=>a+BigInt(b),0n);
if(!(mid>0n&&low0>0n&&low1>0n&&pos0>0n&&pos1>0n&&derivative<0n&&coeffsum<=B))throw Error("region");
let highRejected=M*value(1n,3n,true)<2n*62580n*Q;
let staleRejected=M*value(1n,3n,true,3100n)<2n*A*Q;
if(!highRejected||!staleRejected)throw Error("controls");
return {method:"exact rational Taylor 15/16, rational monomial sums, decimal directed arithmetic, binary integer sqrt; independent starting partition",leaves,visits,maxDepth:depth,minMarginFloor1e15:floor(min*B,Q).toString(),middleMarginFloor1e15:floor(mid*B,M*Q).toString(),lowSigns:[low0>0n,low1>0n],positiveSigns:[pos0>0n,pos1>0n],controls:{overshootSufficientPolynomial62580:highRejected,staleLambdaSufficientPolynomial:staleRejected}};
}
console.log(JSON.stringify(independent(require('../RESULT.json').coefficientLower),null,2));
