function factorAudit(w){
const I=[0,1,2,3],E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],N=BigInt(w.N),d=BigInt(w.den),W=BigInt(w.weights_den);
const det=A=>!A.length?1n:A.length===1?A[0][0]:A[0].reduce((s,a,j)=>s+(j%2?-1n:1n)*a*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a),rat=(a,b)=>{let g=gcd(a,b);return `${a/g}/${b/g}`},dot=(a,b)=>a.reduce((s,t,i)=>s+t*b[i],0n),quad=(M,v)=>dot(v,M.map(r=>dot(r,v)));
const assert=(a,m)=>{if(!a)throw Error(m)};
function norm(v){let g=v.reduce((a,b)=>gcd(a,b),0n);return g?v.map(x=>x/g):v}
function neg(M){let n=M.length;if(!n)return null;let i=M.findIndex((r,k)=>r[k]<0n);if(i>=0)return Array.from({length:n},(_,j)=>j===i?1n:0n);
for(let i=0;i<n;i++)if(M[i][i]===0n)for(let j=0;j<n;j++)if(M[i][j]!==0n){let v=Array(n).fill(0n);v[i]=-(M[i][j]>0n?1n:-1n)*(abs(M[j][j])+abs(M[i][j])+1n);v[j]=abs(M[i][j]);assert(quad(M,v)<0n,"zero pivot");return norm(v)}
let p=M.findIndex((r,k)=>r[k]>0n);if(p<0)return null;let ix=Array.from({length:n},(_,j)=>j).filter(j=>j!==p),a=M[p][p],b=ix.map(i=>M[p][i]),S=ix.map((i,k)=>ix.map((j,l)=>a*M[i][j]-b[k]*b[l])),g=S.flat().reduce((a,b)=>gcd(a,b),0n);if(g)S=S.map(r=>r.map(t=>t/g));let y=neg(S);if(!y)return null;let v=Array(n).fill(0n);v[p]=-dot(b,y);ix.forEach((i,k)=>v[i]=a*y[k]);v=norm(v);assert(quad(M,v)<0n,"Schur");return v}
function basis(D){let ex=[];for(let i=0;i<=D;i++)for(let j=0;i+2*j<=D;j++)for(let k=0;i+2*j+3*k<=D;k++)ex.push([i,j,k]);return ex.sort((a,b)=>a[0]+2*a[1]+3*a[2]-b[0]-2*b[1]-3*b[2]||a[0]-b[0]||a[1]-b[1]||a[2]-b[2])}
function compact(M,v){let mx=v.reduce((a,b)=>abs(b)>a?abs(b):a,0n);for(let z of [10n,100n,1000n,10000n,100000n,1000000n,10000000n,100000000n]){let c=norm(v.map(x=>{let y=abs(x)*z;return (x<0n?-1n:1n)*((2n*y+mx)/(2n*mx))}));if(quad(M,c)<0n)return c}return v}
let bins={};for(const row of w.support){let a=BigInt(row[6]),G=I.map(i=>I.map(j=>i===j?d:0n));E.forEach(([i,j],k)=>G[i][j]=G[j][i]=BigInt(row[k]));let g4=det(G);for(let j=0;j<4;j++){let A=I.filter(i=>i!==j),G3=A.map(i=>A.map(k=>G[i][k])),g3=det(G3),u=[G3[0][1],G3[0][2],G3[1][2]].sort((a,b)=>a<b?-1:a>b?1:0),key=u.join(","),b=bins[key]||{u,x:u[0]+u[1]+u[2],y:u[0]*u[1]+u[0]*u[2]+u[1]*u[2],z:u[0]*u[1]*u[2],a:0n,b:0n};b.a+=a*g3;b.b+=a*g4;bins[key]=b}}
const cells=Object.values(bins);
const sum=a=>a.reduce((s,t)=>s+t,0n),prod=a=>a.reduce((s,t)=>s*t,1n);
const pairSum=a=>a[0]*a[1]+a[0]*a[2]+a[1]*a[2];
const factors=[
["one",0,b=>1n],
["sum_upper_slacks",1,b=>sum(b.u.map(t=>d-2n*t))],
["sum_lower_slacks",1,b=>sum(b.u.map(t=>d+t))],
["sum_norm_slacks",2,b=>sum(b.u.map(t=>d*d-t*t))],
["pair_upper_slacks",2,b=>pairSum(b.u.map(t=>d-2n*t))],
["pair_lower_slacks",2,b=>pairSum(b.u.map(t=>d+t))],
["pair_difference_squares",2,b=>(b.u[0]-b.u[1])**2n+(b.u[0]-b.u[2])**2n+(b.u[1]-b.u[2])**2n],
["sum_dot_squares",2,b=>sum(b.u.map(t=>t*t))],
["product_upper_slacks",3,b=>prod(b.u.map(t=>d-2n*t))],
["product_lower_slacks",3,b=>prod(b.u.map(t=>d+t))],
["triple_gram_determinant",3,b=>d**3n+2n*b.z-d*sum(b.u.map(t=>t*t))],
["sum_mixed_slacks",2,b=>sum(b.u.map(t=>(d-2n*t)*(d+t)))],
["upper_lower_product",2,b=>sum(b.u.map(t=>d-2n*t))*sum(b.u.map(t=>d+t))],
["product_norm_slacks",6,b=>prod(b.u.map(t=>d*d-t*t))],
["product_mixed_slacks",6,b=>prod(b.u.map(t=>(d-2n*t)*(d+t)))]
];
let result={};
for(const side of ["lower","upper"]){let tried=0,found=[],minDegree=null;
for(let total=0;total<=12;total++){
 for(const [name,fd,h] of factors){if(total<fd||(total-fd)%2)continue;let D=(total-fd)/2,ex=basis(D),M=ex.map(()=>ex.map(()=>0n));tried++;
 for(const b of cells){let H=h(b);assert(H>=0n,"nonnegative factor on support");let gap=side==="lower"?100n*(N-3n)*b.b-1339n*d*b.a:2101n*d*b.a-100n*(N-3n)*b.b;let v=ex.map(([i,j,k])=>b.x**BigInt(i)*b.y**BigInt(j)*b.z**BigInt(k)*d**BigInt(D-i-2*j-3*k));for(let i=0;i<v.length;i++)for(let j=0;j<v.length;j++)M[i][j]+=H*gap*v[i]*v[j]}
 let v=neg(M);if(!v)continue;v=compact(M,v);let q=quad(M,v),normA=0n;assert(q<0n,"frozen separator");for(const b of cells){let z=ex.map(([i,j,k])=>b.x**BigInt(i)*b.y**BigInt(j)*b.z**BigInt(k)*d**BigInt(D-i-2*j-3*k));normA+=h(b)*b.a*dot(z,v)**2n}assert(normA>0n,"anchor weight");
 found.push({factor:name,factor_degree:fd,square_root_degree:D,total_weight_degree:total,terms:ex.map((e,i)=>({exponents:e,coefficient:String(v[i])})).filter(t=>t.coefficient!=="0"),gap:rat(q,100n*d**BigInt(4+total)*W),conditional_gap:rat(q,100n*d*normA),anchor_weight:rat(normA,d**BigInt(3+total)*W)});
 }
 if(found.length){minDegree=total;break}
}
result[side]={tested:tried,minDegree,found};
}
return result;
}
if(require.main===module){const fs=require('fs');for(const p of process.argv.slice(2))console.log(JSON.stringify(factorAudit(JSON.parse(fs.readFileSync(p,'utf8'))),null,2));}
module.exports={factorAudit};
