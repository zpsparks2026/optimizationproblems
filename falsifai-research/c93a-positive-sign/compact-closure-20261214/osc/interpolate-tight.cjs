/* Author-side Fourier integration of panel interpolation. Source-dependent; not native. */
function interpolate(g) {
const S=10n**50n, N=960,n=48,B=20,M=140,rn=2752003n,rd=5000000n;
const fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b),fac=k=>{let a=1n;for(let j=2;j<=k;j++)a*=BigInt(j);return a},bin=(n,k)=>fac(n)/(fac(k)*fac(n-k));
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sc=(a,c)=>c>=0n?[a[0]*c,a[1]*c]:[a[1]*c,a[0]*c],div=(a,d)=>[fl(a[0],d),ce(a[1],d)],Z=[0n,0n];
if(g.N!==N||g.n!==n||g.B!==B||g.scale!==String(S)||g.grid.length!==N+1||g.H!=="1242753095707450004")throw Error("grid shape");
const grid=g.grid.map(x=>{let a=x.map(BigInt);if(a[0]>a[1])throw Error("reversed grid interval");return a});
const D=fac(n),basis=[];
for(let j=0;j<=n;j++){let p=[1n];for(let i=0;i<=n;i++)if(i!==j){let q=Array(p.length+1).fill(0n);for(let k=0;k<p.length;k++){q[k]-=BigInt(i-24)*p[k];q[k+1]+=24n*p[k]}p=q}let c=bin(n,j)*((n-j)%2?-1n:1n);basis.push(p.map(x=>x*c))}
let identities=0;
for(let i=0;i<=n;i++)for(let j=0;j<=n;j++){let z=basis[j].reduce((a,c,k)=>a+c*BigInt(i-24)**BigInt(k)*24n**BigInt(n-k),0n);if(z!==(i===j?D*24n**48n:0n))throw Error("cardinal identity");identities++}
for(let k=0;k<=n;k++)for(let l=0;l<=n;l++){let z=basis.reduce((a,p,j)=>a+p[l]*BigInt(j-24)**BigInt(k),0n);if(z!==(l===k?D*24n**BigInt(k):0n))throw Error("monomial identity");identities++}
const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a},weights=[];
for(let k=0;k<=M;k++){let L=1n;for(let l=k%2;l<=n;l+=2){let x=BigInt(l+k+1);L=L/gcd(L,x)*x}let row=basis.map(p=>{let x=0n;for(let l=k%2;l<=n;l+=2)x+=2n*p[l]*(L/BigInt(l+k+1));return x});weights.push({row,den:D*L});for(let t=0;t<=n;t++){let x=row.reduce((a,w,j)=>a+w*BigInt(j-24)**BigInt(t),0n);let target=(k+t)%2?0n:2n*D*L*24n**BigInt(t);if(x*BigInt(k+t+1)!==target)throw Error("moment identity");identities++}}
const panels=[];for(let b=0;b<B;b++){let moments=[];for(let k=0;k<=M;k++){let v=Z;for(let j=0;j<=n;j++)v=add(v,sc(grid[b*n+j],weights[k].row[j]));moments.push(div(v,weights[k].den))}panels.push(moments.map(x=>x.map(String)))}
const H=BigInt(g.H),err=ce(S*2n*rn*H*fac(n)*(21n*rn)**49n,rd*(rd*BigInt(N))**49n);
if(err>=S/10n**14n)throw Error("interpolation error");
return {scale:String(S),N,n,B,M,identities,interpolationErrorScaled:String(err),panels};
}


module.exports=interpolate;
