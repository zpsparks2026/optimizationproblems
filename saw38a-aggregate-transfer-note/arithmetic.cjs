'use strict';
function gate(n,d,C){const D=1n<<120n,P=2629370000000n,Q=2629370040052n,N=54060n;if(!/^[0-9]+$/.test(n)||!/^[0-9]+$/.test(d)||!/^[0-9]+$/.test(C))throw Error("nonnegative integer strings only");let a=BigInt(n),b=BigInt(d),c=BigInt(C);if(b===0n||c>=D)throw Error("invalid denominator/correction");let t=D*(Q-N*(Q-P))/Q,m=D*a/b,margin=t*m/D+c-D,req=((D-c+1n)*D+t-1n)/t;return{scale:D.toString(),tLower:t.toString(),conditionalCorrection:c.toString(),aggregateFloor:m.toString(),requiredAggregateD120:req.toString(),marginNumerator:margin.toString(),pass:margin>0n}}
if(process.argv.length!==5)throw Error('usage: node arithmetic.cjs NUM DEN CORRECTION_D120');
console.log(JSON.stringify(gate(...process.argv.slice(2)),null,2));
