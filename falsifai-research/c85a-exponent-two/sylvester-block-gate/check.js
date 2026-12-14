"use strict";
function replay(){
 const zero=[0n],one=[1n];const trim=a=>{while(a.length>1&&a[a.length-1]===0n)a.pop();return a};
 const add=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n)));
 const neg=a=>a.map(x=>-x),sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return trim(c)};
 const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
 const det=A=>A.length===0?one:A[0].reduce((s,x,j)=>add(s,mul(j%2?neg(x):x,det(A.slice(1).map(row=>row.filter((_,k)=>k!==j))))),zero);
 const adj=A=>A.map((_,i)=>A.map((__,j)=>{let v=det(A.filter((_,k)=>k!==j).map(row=>row.filter((_,k)=>k!==i)));return (i+j)%2?neg(v):v}));
 const mm=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((s,x,k)=>add(s,mul(x,B[k][j])),zero)));
 let count=0,negative=0,cases=0;const check=x=>{if(!x)throw Error("positive");count++};const reject=x=>{if(x)throw Error("negative");negative++};
 for(let a=1;a<=3;a++)for(let c=1;c<=3;c++){let m=a*c;if(m>6)continue;for(let seed=1;seed<=6;seed++){
   let val=(i,j,k)=>BigInt((seed*(i+3)+j*7+k*11+i*j*3)%9-4);
   let M=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>{let x=Math.floor(i/c),y=i%c,u=Math.floor(j/c),v=j%c;let A=(y===v?val(x,u,0):0n)-(x===u?val(v,y,1):0n),B=(y===v?val(x,u,2):0n)-(x===u?val(v,y,3):0n);return trim([A,B,i===j?1n:0n])}));
   let D=det(M),J=adj(M),P=mm(J,M),Q=mm(M,J);check(D.length===2*m+1&&D[2*m]===1n);
   for(let i=0;i<m;i++)for(let j=0;j<m;j++){check(eq(P[i][j],i===j?D:zero));check(eq(Q[i][j],i===j?D:zero))}
   let F=Array.from({length:m},(_,i)=>[[i===0?1n:0n,val(i,0,4),val(i,1,4),val(i,2,4)]]);
   let delta=F.map(([f])=>[trim([0n,0n,0n,f[1],2n*f[2],3n*f[3]])]); // n*D F
   let N=BigInt(2*m+3), scaled=mm(M,F).map(([v])=>[v.map(x=>N*x)]);
   let residual=scaled.map(([v],i)=>[sub(v,delta[i][0])]);
   let left=mm(J,residual),rhs=mm(J,delta);
   for(let i=0;i<m;i++)check(eq(left[i][0],sub(mul(D,F[i][0]).map(x=>N*x),rhs[i][0])));
   let wrong=M.map(row=>row.map(v=>trim(v.slice(0,2))));reject(det(wrong).length===2*m+1);
   let f=F[0][0];let inv=[1n];for(let k=1;k<=2*m;k++){let v=0n;for(let j=1;j<=Math.min(k,f.length-1);j++)v+=f[j]*inv[k-j];inv.push(-v)}
   let prod=mul(f,inv);for(let k=0;k<=2*m;k++)check((prod[k]||0n)===(k===0?1n:0n));
   if(f[1]!==0n){let bad=inv.slice();bad[1]=-bad[1];reject((mul(f,bad)[1]||0n)===0n)}
   cases++;
 }}
 // 4/15 and 64/225 weighted geometric sums; strict 64/165 coefficient
 check(4n*16n===64n);check(15n*15n===225n);check(15n*64n*165n===64n*11n*225n);
 reject(64n*11n>=15n*64n);
 return {cases,positive_exact_checks:count,negative_controls_rejected:negative,scope:"integer polynomial identities and scalar constants only, not universal proof or native execution"};
}
console.log(JSON.stringify(replay(),null,2));
