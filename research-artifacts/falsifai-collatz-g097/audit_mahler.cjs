function auditMahler(){
const abs=x=>x<0n?-x:x;const ok=(x,s)=>{if(!x)throw Error(s)};const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
function det(A){let n=A.length,s=1n,p=1n;for(let i=0;i<n-1;i++){let j=i;while(j<n&&!A[j][i])j++;if(j===n)return 0n;if(j!==i){[A[i],A[j]]=[A[j],A[i]];s=-s}let a=A[i][i];for(let j=i+1;j<n;j++){for(let k=i+1;k<n;k++){let v=A[j][k]*a-A[j][i]*A[i][k];ok(v%p===0n,"Bareiss");A[j][k]=v/p}A[j][i]=0n}p=a}return s*A[n-1][n-1]}
function res(F,B){let d=F.length-1,r=B.length-1,rows=[];for(let i=0;i<r;i++){let a=Array(d+r).fill(0n);F.forEach((v,j)=>a[i+j]=v);rows.push(a)}for(let i=0;i<d;i++){let a=Array(d+r).fill(0n);B.forEach((v,j)=>a[i+j]=v);rows.push(a)}return abs(det(rows))}
function mul(a,b){let c=Array(a.length+b.length-1).fill(0n);a.forEach((v,i)=>b.forEach((w,j)=>c[i+j]+=v*w));return c}
function subst(F,L){let a=Array((F.length-1)*L+1).fill(0n);F.forEach((v,i)=>a[i*L]=v);return a}
const p=[1n,-1n,0n,1n],phi=[1n,-1n,1n];let c={mahlerNormControls:0,cyclotomicDenseControls:0,scalarGuards:0};
for(let m=3n;m<=35n;m++)for(let k=(3n*m+1n)/2n;k<=5n*m/3n;k++){if(gcd(m,k)!==1n||2n**k<=3n**m)continue;let b=k-m,B=Array(Number(b)+1).fill(0n);B[0]=-3n;B[Number(b)]=2n;
for(let L=1;L<=3;L++)for(let Q=0;Q<=2;Q++){let F=subst(phi,L);for(let i=0;i<Q;i++)F=mul(F,subst(p,i+1));let d=BigInt(F.length-1),V=res(F,B);ok(V>0n&&V*16n**b<=5n**d*31n**b,"Mahler norm");c.mahlerNormControls++}
for(let n=1;n<=7;n++){let F=Array.from({length:2*n+1},(_,i)=>i%2?-1n:1n),V=res(F,B);ok(V>0n&&V<=5n**BigInt(2*n),"dense unit circle");c.cyclotomicDenseControls++}}
for(const v of [3n**12n>2n**19n,5n**3n<2n**7n,31n**24n<2n**119n,763n*32n+2691n*5n===37871n,79n*480n-37871n===49n,2n**2048n>24000n,64n-36n-27n===1n,16n*16n<31n*9n]){ok(v,"exact scalar");c.scalarGuards++}
for(let j=18n;j<=64n;j++){ok(4200n*(j+2n)<2n**j,"R floor");c.scalarGuards++}
return c}
console.log(JSON.stringify(auditMahler(),null,2));
