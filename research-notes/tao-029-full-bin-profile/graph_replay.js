'use strict';
function verifyGraph(M,C){
 const ck=(v,s)=>{if(!v)throw Error(s)};
 function det(A){let a=A.map(r=>r.map(BigInt)),prev=1n;for(let k=0;k<a.length-1;k++){let p=a[k][k];ck(p!==0n,"zero pivot");for(let i=k+1;i<a.length;i++)for(let j=k+1;j<a.length;j++){let x=a[i][j]*p-a[i][k]*a[k][j];ck(x%prev===0n,"nonexact Bareiss");a[i][j]=x/prev}for(let i=k+1;i<a.length;i++)a[i][k]=0n;prev=p}return a.at(-1).at(-1)}
 function check(A){ck(A.every((r,i)=>r.every((v,j)=>Number.isSafeInteger(v)&&v>=0&&v===A[j][i])),"bad matrix");let ds=A.map((_,i)=>det(A.slice(0,i+1).map(r=>r.slice(0,i+1))));ck(ds.every(x=>x>0n),"not positive definite");return ds.map(String)}
 const A=check(M),B=check(C);let diag=0,edge=0,non=0;for(let i=0;i<6;i++){diag+=M[i][i];for(let j=i+1;j<6;j++)if(j===i+1)edge+=M[i][j];else non+=M[i][j]}
 const p=BigInt(diag+non)*5000n-2n*4312n*BigInt(edge);ck(p<0n,"path bound");let a=4312n,b=4350n;
 ck(9n*a*a>6n*5000n**2n,"degree");ck((a+b)**2n>3n*5000n**2n,"isolated strong");ck(3n*5000n-6n*a<0n&&6n*5000n-8n*a<0n,"short cycles");ck(C.every((r,i)=>r.every((v,j)=>v===(i===j?5:((i-j+5)%5===1||(i-j+5)%5===4)?3:0))),"C5 matrix");ck(25n*5000n-30n*a<0n,"C5 bound");
 return {leadingMinors:A,cycleMinors:B,pathTraceNumerator:String(p),pathTraceDenominator:5000,diag,edge,non}
}
if(require.main===module){const c=require('./graph_certificate.json');console.log(JSON.stringify(verifyGraph(c.matrix,c.cycle5),null,2));}
module.exports=verifyGraph;
