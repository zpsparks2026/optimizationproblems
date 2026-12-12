// Independent exact aggregation of actual per-height credits; no GL counts claimed.
function verifyHeightCredits(x){
 const assert=(q,m)=>{if(!q)throw Error(m)},D=BigInt(x.D),S=BigInt(x.rateDen);
 assert(D===1n<<176n&&S===1000000000000n,"scales");
 function pascal(m){let a=[1n];for(let j=0;j<m;j++){let v=[0n,...a],w=[...a,0n];a=v.map((z,i)=>z+w[i]);}return a}
 function product(m){let a=[1n];for(let j=0;j<m;j++){assert(a[j]*BigInt(m-j)%BigInt(j+1)===0n,"noninteger binomial");a.push(a[j]*BigInt(m-j)/BigInt(j+1));}return a}
 function dot(a,b){assert(a.length===b.length,"length");return a.reduce((s,v,i)=>s+v*b[i],0n)}
 let rows=[],coefficientChecks=0,endpointChecks=0,raisedRejected=0,denominatorRejected=0,rangeChecks=0;
 assert(JSON.stringify(x.rows.map(z=>z.b))===JSON.stringify([144,182,183,252,641]),"arity identity");
 for(const row of x.rows)for(const [kind,m,rate,credits,num,den] of [
   ["B",row.b,row.Bfloor,row.Bcredits,row.Bnumerator,row.Bdenominator],
   ["eta",row.b-1,row.etaFloor,row.etaCredits,row.etaNumerator,row.etaDenominator]]){
   let a=pascal(m),b=product(m);assert(a.length===credits.length,"all heights present");
   for(let i=0;i<a.length;i++){assert(a[i]===b[i],"Pascal disagreement");coefficientChecks++}
   let c=credits.map(BigInt);for(let v of c){assert(v>=0n&&v<=D,"credit range");rangeChecks++}
   assert(a.reduce((s,z)=>s+z,0n)===1n<<BigInt(m),"denominator sum");
   let N=dot(a,c),E=D<<BigInt(m),F=BigInt(rate);
   assert(N===BigInt(num)&&E===BigInt(den),"archived aggregate");
   assert(S*N>F*E,"strict floor");endpointChecks++;
   assert(S*N<(F+1n)*E,"raised rate control");raisedRejected++;
   assert(S*N<F*(2n*E),"double denominator control");denominatorRejected++;
   rows.push({b:row.b,kind,strict:true,credits:c.length,raisedRejected:true,wrongDoubleDenRejected:true})
 }
 return {coefficientChecks,rangeChecks,endpointChecks,raisedRejected,denominatorRejected,rows,scope:"Actual pinned per-height credit arrays, independent Pascal and multiplicative binomial agreement; not exact GL counts, Lean execution, or native receipt."};
}
if(typeof module!=="undefined")module.exports={verifyHeightCredits};
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(verifyHeightCredits(JSON.parse(require("fs").readFileSync(process.argv[2],"utf8"))),null,2));
