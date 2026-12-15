// Exact fixed-height projected dot minimum regression. No floating comparisons decide a result.
const D=4, B=1000000000n;
function isqrt(n){if(n<0n)throw Error("negative");let x=0n,y=1n;while(y*y<=n)y*=2n;while(y-x>1n){let m=(x+y)/2n;if(m*m<=n)x=m;else y=m}return x}
function canonical(terms){let a=Array(17).fill(0);for(const [n,s] of terms){if(!n)continue;let k=Math.floor(Math.sqrt(n));while(n%(k*k))k--;a[n/(k*k)]+=s*k}return a}
const bounds=Array.from({length:17},(_,n)=>{let x=isqrt(BigInt(n)*B*B);return [x,x*x===BigInt(n)*B*B?x:x+1n]});
function sign(terms){let a=canonical(terms);if(a.every(x=>x===0))return 0;let lo=0n,hi=0n;for(let i=1;i<=16;i++){let c=BigInt(a[i]);lo+=c*(c>=0n?bounds[i][0]:bounds[i][1]);hi+=c*(c>=0n?bounds[i][1]:bounds[i][0])}if(lo>0n)return 1;if(hi<0n)return -1;throw Error("unresolved exact interval")}
function extreme(s){return Array.from({length:4},(_,i)=>Math.max(0,Math.min(D,s-i*D)))}
const grid=[];for(let a=0;a<=D;a++)for(let b=0;b<=D;b++)for(let c=0;c<=D;c++)for(let d=0;d<=D;d++){let p=[a,b,c,d];grid.push({p,s:a+b+c+d})}
let tested=0,equalities=0,strict=0;
for(const {p,s} of grid)for(const {p:q,s:t} of grid){let e=extreme(s),f=extreme(t).reverse(),terms=[];for(let i=0;i<4;i++)terms.push([p[i]*q[i],1],[e[i]*f[i],-1]);let z=sign(terms);if(z<0)throw Error("counterexample");tested++;if(z===0)equalities++;else strict++}
let attained=0;for(let s=0;s<=16;s++)for(let t=0;t<=16;t++){let e=extreme(s),f=extreme(t).reverse();if(e.reduce((a,b)=>a+b,0)!==s||f.reduce((a,b)=>a+b,0)!==t)throw Error("sum");attained++}
if(sign([[4,1],[1,-1]])!==1||sign([[1,1],[4,-1]])!==-1||sign([[8,1],[2,-2]])!==0)throw Error("controls");
console.log(JSON.stringify({gridDenominator:D,comparisons:tested,equalities,strict,attainedHeightPairs:attained,signControls:3}));
