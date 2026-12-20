function check(){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
const f=(a,b=0n,d=1n)=>{a=BigInt(a);b=BigInt(b);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){a=-a;b=-b;d=-d}const g=gcd(gcd(a,b),d);return[a/g,b/g,d/g]};
const Z=f(0),I=f(1),t=f(-1,1,2),is0=x=>x[0]===0n&&x[1]===0n,add=(x,y)=>f(x[0]*y[2]+y[0]*x[2],x[1]*y[2]+y[1]*x[2],x[2]*y[2]),neg=x=>f(-x[0],-x[1],x[2]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>f(x[0]*y[0]+5n*x[1]*y[1],x[0]*y[1]+x[1]*y[0],x[2]*y[2]),div=(x,y)=>mul(x,f(y[0]*y[2],-y[1]*y[2],y[0]*y[0]-5n*y[1]*y[1])),pow=(x,k)=>{let a=I;for(let j=0;j<k;j++)a=mul(a,x);return a},eq=(x,y)=>is0(sub(x,y)),nn=x=>{let[a,b]=x;if(a>=0n&&b>=0n)return true;if(a<0n&&b<0n)return false;return a>=0n?a*a>=5n*b*b:5n*b*b>=a*a};
const assert=(b,m)=>{if(!b)throw Error(m)}, choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a};
const result=[],stats={systems:0,rows:0,pivots:0,coefficient_nonnegative:0,exact_residuals:0,majorant:0,negative_controls:0};
for(const n of [3,5,7,9]){
const a=Array(n+1).fill(Z),c=Array(n+1).fill(Z);for(let i=1;i<=n;i++)a[i]=f(2*n+i,0,4*n);for(let i=1;i<n;i++)c[i]=sub(I,a[i+1]);
const tm=[I],g=j=>add(mul(t,pow(a[n],j)),mul(pow(t,2),pow(c[n-1],j)));
function term(m){while(tm.length<=m){let r=tm.length,s=Z;for(let j=0;j<r;j++)s=add(s,mul(f(choose(r,j)*BigInt(n)**BigInt(r-j)),mul(g(j),tm[j])));tm.push(div(s,sub(I,g(r))))}return tm[m]}
const key=(xs,w)=>xs.join(",")+"|"+w.join(","),sum=xs=>xs.reduce((a,b)=>a+b,0);
function expand(xs,w){const out=[];function put(ys,z,v,q){if(is0(v))return;assert(sum(ys.map(i=>n-i))===sum(z),"degree");out.push({ys,z,v,q})}
function cross(pre,j,post,v){if(is0(v))return;if(!pre.length){put(post,[...w.slice(1),j],mul(v,pow(t,j)),0);return}
let i=pre[pre.length-1],p=pre.slice(0,-1),go=(letter,y,coef)=>cross(p,letter,[y,...post],mul(v,coef));
if(i===n)cross(p,j,post,mul(v,f(n)));
if(j===1){go(1,i,a[i]);if(i>2)go(2,i-1,a[i-1]);if(i<n){put([...p,i+1,...post],w.slice(1),mul(v,mul(f(i),a[i+1])),0);put([...p,i+1,n,...post],w.slice(1),mul(v,mul(c[i],a[n])),1)}}
else{if(i<n)go(1,i+1,c[i]);go(2,i,c[i-1]);if(i+2<=n)put([...p,i+2,...post],w.slice(1),mul(v,mul(f(i),c[i+1])),0)}}
cross(xs,w[0],[],I);return out}
function* words(l){if(!l){yield [];return}for(const r of words(l-1)){yield[1,...r];yield[2,...r]}}
function* comps(s,r){if(!r){if(!s)yield[];return}for(let j=0;j<=Math.min(s,n-2);j++)for(const v of comps(s-j,r-1))yield[n-j,...v]}
const memo=new Map();
function group(r,l){const tag=r+","+l;if(memo.has(tag))return memo.get(tag);
if(!l){const m=new Map([[key(Array(r).fill(n),[]),[term(r)]]]);memo.set(tag,m);return m}
const states=[];for(const w of words(l))for(const xs of comps(sum(w),r))states.push([xs,w]);const idx=new Map(states.map(([x,w],i)=>[key(x,w),i])),N=states.length,R=l+1,mat=[];
for(let i=0;i<N;i++){const row=Array(N+R).fill(Z);row[i]=I;let lin=Z;
for(const {ys,z,v,q} of expand(...states[i])){if(ys.length===r&&z.length===l){assert(q===0,"linear q");const j=idx.get(key(ys,z));row[j]=sub(row[j],v);lin=add(lin,v)}else{assert(z.length<l||(z.length===l&&ys.length<r),"recursion");const p=group(ys.length,z.length).get(key(ys,z));assert(!!p,"missing state");for(let h=0;h<p.length;h++){assert(h+q<R,"degree exceeds charge");row[N+h+q]=add(row[N+h+q],mul(v,p[h]))}}}
assert(nn(sub(f(3,0,4),lin)),"row bound");mat.push(row)}
const old=mat.map(x=>x.slice());
for(let j=0;j<N;j++){let p=j;while(p<N&&is0(mat[p][j]))p++;assert(p<N,"singular");[mat[p],mat[j]]=[mat[j],mat[p]];const v=mat[j][j];for(let h=j;h<N+R;h++)mat[j][h]=div(mat[j][h],v);for(let i=j+1;i<N;i++){const v=mat[i][j];if(!is0(v))for(let h=j;h<N+R;h++)mat[i][h]=sub(mat[i][h],mul(v,mat[j][h]))}stats.pivots++}
const ans=Array.from({length:N},()=>Array(R).fill(Z));for(let i=N-1;i>=0;i--)for(let q=0;q<R;q++){let v=mat[i][N+q];for(let j=i+1;j<N;j++)v=sub(v,mul(mat[i][j],ans[j][q]));assert(nn(v),"negative coefficient");stats.coefficient_nonnegative++;ans[i][q]=v}
for(let i=0;i<N;i++)for(let q=0;q<R;q++){let v=Z;for(let j=0;j<N;j++)v=add(v,mul(old[i][j],ans[j][q]));assert(eq(v,old[i][N+q]),"residual");stats.exact_residuals++}
stats.systems++;stats.rows+=N;const m=new Map(states.map(([x,w],i)=>[key(x,w),ans[i]]));memo.set(tag,m);return m}
const k=(n-1)/2, p=group(1,k).get(key([2],[...Array(k-1).fill(2),1])),q=group(1,k-1).get(key([3],Array(k-1).fill(2)));
let den=Z;for(let j=0;j<n;j++)den=add(den,pow(t,j));const w1=div(pow(t,n-1),den);
const coeff=p.map((x,j)=>mul(w1,add(mul(mul(t,c[1]),x),mul(c[2],q[j]||Z))));let K=Z,mass=Z;for(let j=0;j<coeff.length;j++){K=add(K,j%2?coeff[j]:neg(coeff[j]));mass=add(mass,coeff[j])}
if(n===3)assert(eq(K,f(-7797,-19167,136004)),"prior n3");
if(n===5)assert(eq(K,sub(f(1707445131534738645n,0n,11088957525767281324n),f(0n,24611117181575045205n,121978532783440094564n))),"prior n5");
assert(nn(neg(K))&&!is0(K),"known sign");assert(!eq(K,neg(mass)),"quadratic sign mutation not rejected");stats.negative_controls++;
const approx=x=>(Number(x[0])+Math.sqrt(5)*Number(x[1]))/Number(x[2]); // display only; exact triples retained
result.push({n,k,coefficients:coeff.map(x=>x.map(String)),K:K.map(String),mass:mass.map(String),K_display:approx(K),mass_display:approx(mass)});
}
// Verify combinatorial coefficient formula with unit linear/quadratic weights; cap included.
for(const H of [3,5,8,128]){const m=new Map();function C(r,k,q){if(q<0||q>k)return 0n;if(!k)return q===0?1n:0n;let key=[r,k,q].join(",");if(!m.has(key))m.set(key,BigInt(Math.min(r,H))*(C(r,k-1,q)+C(r+1,k-1,q-1)));return m.get(key)}
for(let r=1;r<=7;r++)for(let k=0;k<=18;k++)for(let q=0;q<=k;q++){let h=Array(k-q+1).fill(0n);h[0]=1n;let prod=1n;for(let i=0;i<=q;i++){let v=BigInt(Math.min(r+i,H));if(i<q)prod*=v;for(let j=1;j<h.length;j++)h[j]+=v*h[j-1]}assert(C(r,k,q)===prod*h[k-q],"complete homogeneous formula");stats.majorant++;}}
return {result,stats}
}
console.log(JSON.stringify(check(),null,2));
