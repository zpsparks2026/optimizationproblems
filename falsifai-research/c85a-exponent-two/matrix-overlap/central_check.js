"use strict";
function checkCentral(){
 let wordTests=0,badPrefix=0,unitaryDetChecks=0;const prefix=(a,b)=>a.startsWith(b)||b.startsWith(a);
 for(let N=1;N<=12;N++)for(let k=1;k<=N;k++)for(let j=0;j<(1<<k);j++){
  const left="W"+"V".repeat(N),word=j.toString(2).padStart(k,"0").replaceAll("0","V").replaceAll("1","W"),right=word+left;
  if(prefix(left,right))throw Error("nonorthogonal word");wordTests++;
 }
 for(let N=1;N<=12;N++){let left="W"+"V".repeat(N);if(prefix(left,left+left))badPrefix++}
 // Exact determinant lower bound for diagonal matrix eigenvalues on a real grid.
 // Not a test of the general singular-value theorem; exact scalar control only.
 for(let d=1;d<=8;d++)for(let r=0;r<=8;r++)for(let t=1;t<=8;t++){
   let det=1n;for(let j=0;j<d;j++){let eig=(j%2===0?1:-1)*r;det*=BigInt(r+t-eig)}
   if(det<BigInt(t)**BigInt(d))throw Error("det bound");unitaryDetChecks++;
 }
 return {word_prefix_orthogonality_checks:wordTests,nonorthogonal_negative_controls:badPrefix,diagonal_determinant_grid_checks:unitaryDetChecks,scope:"exact finite word and scalar controls only; the general theorem is analytical"}
}
console.log(JSON.stringify(checkCentral(),null,2));
