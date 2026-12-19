'use strict';
function certify(coeff){
const Q=1n<<128n,N=1n<<45n,B=10n**15n,L=3081n,D=50000n,AN=62579n,AD=100000n;
const mul=(a,b)=>a*b/Q;
const sqrt=n=>{if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}};
function exp(n,d){if(n<0n||d<=0n)throw Error("exponent");if(n===0n)return [Q,Q];if(n>=N*d)return [0n,2n*Q/N];let a=Q*(N*d-n)/(N*d);for(let j=0;j<45;j++)a=mul(a,a);return [a,a+2n*Q/N>Q?Q:a+2n*Q/N];}
function poly(name,n,d,up=false){let x=up?(Q*n+d-1n)/d:Q*n/d;let a=0n;let terms=coeff[name];let degree=name==="t"?20:21;for(let j=degree;j>=0;j--){a=up?(a*x+Q-1n)/Q:mul(a,x);if(terms[j]!==undefined){let c=BigInt(terms[j]);if(c<0n)throw Error("negative coefficient");a+=up?(c*Q+B-1n)/B:c*Q/B;}}return a;}
function numerator(n,d,up=false,lambda=L){let zn=3n*n-d,zd=2n*d;let c=exp(lambda*(zd-zn),D*zd),e=exp(2n*lambda*zn,D*zd);if(up){let m=(a,b)=>(a*b+Q-1n)/Q;let sr=sqrt(Q*(Q-e[0]));if(sr*sr<Q*(Q-e[0]))sr++;return Q+m(m(c[1],c[1]),poly("u",n,d,true))+m(m(c[1],sr),poly("t",n,d,true)+poly("p",n,d,true));}let sr=sqrt(Q*(Q-e[1]));return Q+mul(mul(c[0],c[0]),poly("u",n,d))+mul(mul(c[0],sr),poly("t",n,d)+poly("p",n,d));}
function margin(a,d,b){return numerator(a,d)*AD*d-AN*Q*(d+3n*b);}
let stack=[[1n,3n,3n,0]],count=0,visited=0,depth=0,min=Q;while(stack.length){let [a,b,d,k]=stack.pop();visited++;let v=margin(a,d,b);if(v>=0n){count++;depth=Math.max(depth,k);let m=v/(AD*d);if(m<min)min=m;continue;}if(k>=40||visited>2000000)throw Error("coverage failed at "+[a,b,d,k]);stack.push([a+b,2n*b,2n*d,k+1],[2n*a,a+b,2n*d,k+1]);}
let c2=exp(2n*L,D)[0];let lower1=BigInt(coeff.u[1])*Q/B;
let midExact=AD*(Q+mul(c2,poly("u",1n,3n)))-2n*AN*Q;
let sum=Object.values(coeff.u).reduce((s,v)=>s+BigInt(v),0n);
let derivativeNum=2n*D*AD+3n*L*AD-6n*D*AN;
let low0=AD*(Q+c2)-2n*AN*Q;
let low1=5n*AD*(Q+c2)+2n*AD*mul(c2,lower1)-16n*AN*Q;
let pos0=AD*c2-AN*Q,pos1=3n*c2-Q;
if(!(sum<=B&&derivativeNum<0n&&midExact>0n&&low0>0n&&low1>0n&&pos0>0n&&pos1>0n))throw Error("region");
const overshoot=100000n*numerator(1n,3n,true)<2n*62580n*Q;
const staleLambda=100000n*numerator(1n,3n,true,3100n)<2n*AN*Q;
const drop=100000n*Q<2n*AN*Q;
if(!overshoot||!drop||!staleLambda||!(62573n<62578n))throw Error("controls");
return {lambda:"3081/50000",ideal:"62579/100000",finite:"62578/100000",cells:count,visited,maxDepth:depth,minMarginFloor1e15:(min*B/Q).toString(),middleMarginFloor1e15:(midExact*B/(AD*Q)).toString(),uCoefficientSum:sum.toString(),derivativeNumerator:derivativeNum.toString(),lowSigns:[low0>0n,low1>0n],positiveSigns:[pos0>0n,pos1>0n],controls:{overshootSufficientPolynomial62580:overshoot,staleLambdaSufficientPolynomial:staleLambda,zeroCorrelationsAtBoundary:drop}};
}
console.log(JSON.stringify(certify(require('../RESULT.json').coefficientLower),null,2));
