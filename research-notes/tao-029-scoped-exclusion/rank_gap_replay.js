"use strict";
function coeffReplay(){
 const one=x=>new Map([["0000",BigInt(x)]]),add=(a,b)=>{let c=new Map(a);for(const[k,v]of b)c.set(k,(c.get(k)||0n)+v);return new Map([...c].filter(([k,v])=>v!==0n))},scale=(a,s)=>new Map([...a].map(([k,v])=>[k,v*BigInt(s)]).filter(([k,v])=>v!==0n)),mul=(a,b)=>{let c=new Map;for(const[k,v]of a)for(const[l,w]of b){const m=[0,1,2,3].map(i=>Number(k[i])+Number(l[i])).join("");c.set(m,(c.get(m)||0n)+v*w)}return new Map([...c].filter(([k,v])=>v!==0n))},pow=(a,k)=>{let b=one(1);for(let i=0;i<k;i++)b=mul(a,b);return b};
 const X=["1000","0100","0010","0001"].map(k=>new Map([[k,1n]])),lin=cs=>cs.reduce((p,c,i)=>add(p,scale(X[i],c)),one(0));
 const Z=[[-4,-3,-2,-1],[1,-3,-2,-1],[1,2,-2,-1],[1,2,3,-1],[1,2,3,4]].map(lin);
 const [q2,q3,q4]=[2,3,4].map(j=>Z.reduce((p,z)=>add(p,pow(z,j)),one(0)));
 const A=add(scale(q4,500),scale(pow(q2,2),-39));
 const polys=[["lower",add(scale(q4,30),scale(pow(q2,2),-7))],["upper",add(scale(pow(q2,2),13),scale(q4,-20))],["skew",add(scale(pow(q2,3),9),scale(pow(q3,2),-20))],["joint_sign",A],["joint_square",add(pow(A,2),scale(mul(q2,pow(q3,2)),-180625))]];
 const rows=polys.map(([name,p])=>[name,[...p].sort((a,b)=>b[0].localeCompare(a[0])).map(([k,v])=>{if(v<=0n)throw Error("negative coefficient "+name+" "+k);return[k,String(v)]})]);
 const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
 const stats=rows.map(([name,cs])=>{const vs=cs.map(x=>BigInt(x[1]));return [name,vs.length,String(vs.reduce((a,b)=>a<b?a:b)),String(vs.reduce((a,b)=>a>b?a:b)),String(vs.reduce(gcd))]});
 const V=[],mon=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)mon.push([i,j]);for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){const x=Array.from({length:5},(_,k)=>k===i||k===j?3n:-2n);V.push(mon.map(([a,b])=>x[a]*x[b]))}
 function det(M){const A=M.map(r=>r.slice());let d=1n,sign=1n;for(let k=0;k<A.length-1;k++){let p=k;while(p<A.length&&A[p][k]===0n)p++;if(p===A.length)return 0n;if(p!==k){[A[p],A[k]]=[A[k],A[p]];sign=-sign}const pivot=A[k][k];for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++){const n=A[i][j]*pivot-A[i][k]*A[k][j];if(n%d!==0n)throw Error("Bareiss exact division");A[i][j]=n/d}for(let i=k+1;i<A.length;i++)A[i][k]=0n;d=pivot}return sign*A[A.length-1][A.length-1]}
 const D=det(V);if(D!==-91552734375n)throw Error("evaluation determinant");return {rows,stats,determinant:String(D)}
}
const x=coeffReplay(); const raw=JSON.stringify(x.rows); const hash=require("node:crypto").createHash("sha256").update(raw).digest("hex"); if(hash!=="95e1b7698be207a56c36aa833a8db7916c2f4959357f8cd35f4d1a42d5ca7d3e")throw Error("coefficient digest"); console.log(JSON.stringify({stats:x.stats,hash,determinant:x.determinant},null,2));
