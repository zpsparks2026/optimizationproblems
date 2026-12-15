const fs=require('fs');
function audit(raw){
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
const q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]};
const parse=s=>{const p=String(s).split("/");return q(p[0],p[1]??1)};
const add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),str=a=>a[0]+"/"+a[1],dec=a=>Number(a[0])/Number(a[1]),sum=xs=>xs.reduce(add,q(0)),prod=xs=>xs.reduce(mul,q(1));
let checks=0,negativeControls=0;const ck=(v,m)=>{if(!v)throw Error(m);checks++};const bad=(v,m)=>{ck(!v,m);negativeControls++};
const T=q(1027,625),E=sub(mul(q(25),T),q(40)),lowerGram=sub(q(2),div(E,q(2))),tbound=div(E,mul(q(8),lowerGram)),weightFloor=sub(q(1,4),tbound);
ck(cmp(E,q(27,25))===0n,"E");ck(cmp(lowerGram,q(73,50))===0n,"Gram");ck(cmp(tbound,q(27,292))===0n,"center weights norm");ck(cmp(weightFloor,q(23,146))===0n,"positive weight");
const bSlope=add(q(1,9),div(E,mul(q(27),sub(q(4),E))));ck(cmp(bSlope,q(1,8))<0n,"triangle linear bound");const bmax=add(q(4,3),div(E,q(8)));ck(cmp(bmax,q(3,2))<0n,"ridge foot interior");
const cmax=sub(q(4),div(q(4),T));ck(cmp(cmax,q(1608,1027))===0n,"tetra bound");ck(cmp(cmax,q(8,5))<0n,"edge foot interior");ck(cmp(q(5,3),T)>0n,"joint lower x");const xhi=div(sub(cmax,q(4,3)),sub(T,q(4,3)));ck(cmp(xhi,q(3,4))<0n,"joint upper x");const z=q(433,1000);ck(cmp(pow(z,2),q(3,16))<0n,"sqrt guard");const eta=div(z,add(q(3,2),mul(q(2),z)));ck(cmp(eta,q(433,2366))===0n,"share");
bad(cmp(pow(q(434,1000),2),q(3,16))<0n,"inflated z");bad(cmp(add(q(1,9),div(q(28,25),mul(q(27),sub(q(4),q(28,25))))),q(1,8))<=0n,"expanded excess guard");
const p=JSON.parse(raw),poly=p.polynomial.map(parse),fact=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x};
const multinomial=xs=>fact(xs.reduce((a,b)=>a+b,0))/xs.reduce((a,b)=>a*fact(b),1n);
function* compositions(n,k){if(k===1){yield [n];return}for(let i=0;i<=n;i++)for(const tail of compositions(n-i,k-1))yield [i,...tail]}
let terms=0;const floors=[];
for(const row of [p.rows[0],p.rows[p.rows.length-1]]){
const tt=parse(row.T),D=Array.from({length:4},(_,i)=>sub(tt,q(2*i,i+1))),delta=D[3],b=D.map(d=>div(delta,d)),a=[b[0],...b.slice(1).map((v,i)=>sub(v,b[i]))],mom=[];
for(let n=0;n<=5;n++){
let s=q(0);for(const xs of compositions(n,4)){const [r,i,j,k]=xs;const coef=q(multinomial(xs)*6n,BigInt((2*k+1)*(2*j+2*k+2)*(2*i+2*j+2*k+3)));s=add(s,mul(coef,prod(a.map((v,l)=>pow(v,xs[l])))));terms++}
ck(cmp(s,parse(row.m[n]))===0n,"moment source "+row.T+" "+n);mom.push(s)}
const F=mul(div(pow(delta,4),prod(D)),sum(poly.map((v,i)=>mul(v,mom[i]))));ck(cmp(F,parse(row.F))===0n,"floor");floors.push(F)
}
const [F0,F1]=floors;ck(cmp(F1,F0)>0n,"ordered floor");const ext=add(F0,mul(eta,sub(F1,F0)));
const L=q(278863530999534667n,85899345920000000n),pi=q(314159265358979323846n,10n**20n);
const atan=(x,N)=>sum(Array.from({length:N+1},(_,i)=>mul(q(i%2?-1:1,2*i+1),pow(x,2*i+1))));
const piLo=sub(mul(q(16),atan(q(1,5),39)),mul(q(4),atan(q(1,239),40)));ck(cmp(piLo,pi)>0n,"Machin lower");
const pi2=pow(pi,2),den=sub(mul(q(9,8),pi2),L);ck(cmp(den,q(0))>0n,"positive denominator");const upper=div(mul(div(pi2,q(2)),sub(q(1),ext)),den);const endpoint=q((upper[0]*10n**12n)/upper[1]+1n,10n**12n);const external=q(6278220686657682n,10n**16n);ck(cmp(upper,endpoint)<0n,"strict rounding");ck(cmp(endpoint,external)<0n,"competitive");const oldShare=q(77,454),oldUpper=div(mul(div(pi2,q(2)),sub(q(1),add(F0,mul(oldShare,sub(F1,F0))))),den);bad(cmp(oldUpper,external)<0n,"old one-share guard");
function solve(M,v){M=M.map((r,i)=>[...r,v[i]]);const n=M.length;for(let j=0;j<n;j++){let k=j;while(k<n&&M[k][j][0]===0n)k++;if(k===n)throw Error("singular");[M[k],M[j]]=[M[j],M[k]];const pivot=M[j][j];for(let s=j;s<=n;s++)M[j][s]=div(M[j][s],pivot);for(let i=0;i<n;i++)if(i!==j){const m=M[i][j];for(let s=j;s<=n;s++)M[i][s]=sub(M[i][s],mul(m,M[j][s]))}}return M.map(r=>r[n])}
function radius(d,h){const M=Array.from({length:h-1},(_,i)=>Array.from({length:h-1},(_,j)=>div(sub(add(d[0][i+1],d[0][j+1]),d[i+1][j+1]),q(2))));const v=Array.from({length:h-1},(_,i)=>div(d[0][i+1],q(2)));const a=solve(M,v),weights=[sub(q(1),sum(a)),...a];return {r:sum(a.map((x,i)=>mul(x,v[i]))),weights}}
const edges=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)edges.push([i,j]);let samples=0,short=0,largestC=q(0),minX=q(1),maxX=q(0),minWeight=q(1);
for(const xs of compositions(4,11)){
const d=Array.from({length:5},()=>Array.from({length:5},()=>q(0)));
for(let k=0;k<10;k++){const [i,j]=edges[k];d[i][j]=d[j][i]=add(q(4),mul(E,q(xs[k],4)))}
const r3=radius(d,3),r4=radius(d,4),r5=radius(d,5),f=sum([sub(d[0][1],q(4)),sub(d[0][2],q(4)),sub(d[1][2],q(4))]);samples++;
for(const w of r4.weights){ck(cmp(w,weightFloor)>=0n,"grid positive weight");if(cmp(w,minWeight)<0n)minWeight=w}
ck(cmp(r3.r,add(q(4,3),div(f,q(8))))<=0n,"grid b");
ck(cmp(r4.r,add(q(3,2),div(f,q(16))))>=0n,"grid c lower");
if(cmp(r5.r,T)<=0n){short++;ck(cmp(r4.r,cmax)<=0n,"grid c upper");const xx=div(sub(r4.r,r3.r),sub(T,r3.r));ck(cmp(xx,q(1,2))>=0n&&cmp(xx,q(3,4))<=0n,"grid x");if(cmp(xx,minX)<0n)minX=xx;if(cmp(xx,maxX)>0n)maxX=xx;if(cmp(r4.r,largestC)>0n)largestC=r4.r}
}
return {checks,negativeControls,terms,samples,short_samples:short,weight_floor:str(weightFloor),b_slope:str(bSlope),bmax:str(bmax),cmax:str(cmax),xhi:str(xhi),z:str(z),eta:str(eta),floors:floors.map(str),q:str(ext),upper:str(upper),upper_approx:dec(upper),rounded:str(endpoint),rounded_decimal:dec(endpoint),comparison_margin:str(sub(external,endpoint)),old_one_share_upper:dec(oldUpper),grid_min_weight:str(minWeight),grid_min_x:str(minX),grid_max_x:str(maxX),grid_max_c:str(largestC)}
}
console.log(JSON.stringify(audit(fs.readFileSync(process.argv[2],'utf8')),null,2));
