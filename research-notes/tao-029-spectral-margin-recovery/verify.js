'use strict';
function check(){
 const H=[5864752n,133844041n,923810912n,1437065124n,-3785716368n,-10427454354n,0n,11663058420n,0n,-6155503055n], E=[-512,-416,-404,-401,-398,-392,-368,-320,-272,-248,-236,-224,-128,-80,-56,-50,-44,-32,64,256].map(BigInt);
 const C=(n,k)=>{if(k<0||k>n)return 0n;let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n+1-i)/BigInt(i);return c},gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
 const assert=(x,msg)=>{if(!x)throw Error(msg)};
 const Q=(n,d=1n)=>{if(d<0n){n=-n;d=-d}let g=gcd(n,d);return[n/g,d/g]},add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),eq=(a,b)=>a[0]*b[1]===b[0]*a[1];
 let P=[[Q(1n)],[Q(0n),Q(1n)]];for(let k=1;k<9;k++){let a=Array.from({length:k+2},(_,i)=>add(i>0?mul(P[k][i-1],Q(BigInt(2*k+3),BigInt(k+3))):Q(0n),i<P[k-1].length?mul(P[k-1][i],Q(-BigInt(k),BigInt(k+3))):Q(0n)));P.push(a)}
 let cs={1:Q(597217n,1250000n),3:Q(13814619n,10000000n),4:Q(11267013n,10000000n),5:Q(6105683n,10000000n),9:Q(293189n,2000000n)},c0=Q(-209161n,2000000n),D=1280000000n;
 for(let j=0;j<10;j++){let q=j===0?c0:Q(0n);for(let [k,v] of [[2,Q(1n)],...Object.entries(cs).map(([k,v])=>[Number(k),v])])if(j<P[k].length)q=add(q,mul(P[k][j],mul(v,Q(-1n))));assert(eq(q,Q(H[j],D)),"Gegenbauer identity")}
 const h=H.slice();h[0]-=135n;let mn=null,loc=null,rows=[],checks=0,controls=0,den=362880n*512n**9n;
 assert(E[0]===-512n&&E.at(-1)===256n,"cover endpoints");
 function expand(a,b,coeff,scale){let z=Array(10).fill(0n);for(let k=0;k<10;k++)for(let i=0;i<=k;i++)for(let j=0;j<=9-k;j++)z[i+j]+=coeff[k]*C(k,i)*(-a)**BigInt(k-i)*C(9-k,j)*b**BigInt(9-k-j)*(-1n)**BigInt(j);return z.map((v,j)=>v*512n**BigInt(j)-scale*h[j]);}
 for(let i=0;i<E.length-1;i++){const a=E[i],b=E[i+1],d=b-a;assert(d>0n,"cover order");let p=h.map((_,k)=>h.slice(k).reduce((s,v,j)=>s+v*C(j+k,k)*a**BigInt(j)*d**BigInt(k)*512n**BigInt(9-j-k),0n));let B=p.map((_,k)=>p.slice(0,k+1).reduce((s,v,j)=>s+v*C(k,j)*(362880n/C(9,j)),0n));for(let j=0;j<10;j++){assert(B[j]>0n,"Bernstein positivity");if(mn===null||B[j]<mn){mn=B[j];loc=[i,j]}}let co=B.map((v,k)=>v*C(9,k)),scale=den*d**9n,g=co.reduce(gcd,scale);co=co.map(x=>x/g);scale/=g;let z=expand(a,b,co,scale);assert(z.every(x=>x===0n),"independent homogeneous expansion");checks+=z.length;let bad=co.slice();bad[i%10]++;assert(expand(a,b,bad,scale).some(x=>x!==0n),"mutation");controls++;rows.push({a:String(a),b:String(b),coeff:co.map(String),scale:String(scale)});}
 let sum=Object.values(cs).reduce(add,Q(0n)),cap=mul(Q(4n,5n),add(mul(Q(43n),add(Q(1n),sum)),mul(Q(1806n),add(c0,Q(-135n,D)))));assert(eq(cap,Q(9651653967n,800000000n)),"cap arithmetic");let min=Q(mn,den);assert(min[0]<min[1],"136 margin certificate negative control");controls++;return {source:"Claude S07, December 9, 2026",shift:"135",intervals:rows.length,positive_bernstein:190,independent_expansion_coefficients:checks,gegenbauer_coefficients:10,negative_controls:controls,min_shifted_coefficient:min.map(String),min_location:loc,cap:cap.map(String),rows};
}
console.log(JSON.stringify(check(),null,2));
