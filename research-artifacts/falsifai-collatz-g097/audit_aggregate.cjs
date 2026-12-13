function aggregateAudit(){
function ok(v,m){if(!v)throw Error(m)}
function ceilSqrtRatio(a,b){let lo=0n,hi=1n;while(hi*hi*b<a)hi*=2n;while(hi-lo>1n){let x=(lo+hi)/2n;if(x*x*b>=a)hi=x;else lo=x}return hi}
let c={optimalReturnControls:0,aggregateBudgetControls:0,scalarGuards:0};
for(let m=512n;m<=8192n;m*=2n)for(let d=1n;d<=64n;d++)for(let h=1n;h<=64n;h++){if(36n*d*h>m)continue;let q=ceilSqrtRatio(m*h,2n*d),N=q-1n;ok(N>=1n&&N<m,"N scope");ok((q-1n)**2n*2n*d<m*h&&q*q*2n*d>=m*h,"ceil");let U=2n*N*d*q+m*h;ok(U*U<8n*d*h*m*q*q,"strict sqrt cost");c.optimalReturnControls++}
for(let m=1024n;m<=1048576n;m*=2n){for(let n=1n;n<=16n;n++){let costs=[],sum=0n;for(let i=1n;i<=n;i++){let d=i,h=1n+i%5n;let t=ceilSqrtRatio(d*h,1n);costs.push([d,h]);sum+=t}if(36n*sum*sum>m)continue;let U=0n,V=1n;for(let [d,h] of costs){let q=ceilSqrtRatio(m*h,2n*d),N=q-1n;U=U*q+(2n*N*d*q+m*h)*V;V*=q}ok(2n*U<m*V,"aggregate half margin");c.aggregateBudgetControls++}}
for(const v of [8n<9n,79n*15n-763n===422n,2n*422n-750n===94n,47n*2n===94n]){ok(v,"guard");c.scalarGuards++}
return c}
console.log(JSON.stringify(aggregateAudit(),null,2));
