/* Conditional author-side compact evaluator error audit. No upstream witness data redistributed. */
function polynomialAudit(d){
const S=BigInt(d.scale),abs=x=>x<0n?-x:x,ceil=(a,b)=>(a+b-1n)/b,fac=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x},Rnum=550400601n,Rden=1000000000n;
if(S!==10n**50n||d.N!==960||d.n!==48||d.B!==20||d.quadratureIdentities!==49||d.momentResidualIntervals.length!==61)throw Error("source shape");
let q=BigInt(d.quadratureErrorScaled),rows=[];if(q<=0n)throw Error("quadrature error");
for(let K=20;K<=26;K++){
let errors=[];
for(let j=0;j<=2;j++){
let coeff=0n;
for(let k=0;k<=K;k++){if(2*k<j)continue;let [a,b]=d.momentResidualIntervals[k].map(BigInt);if(a>b)throw Error("reversed interval");let mid=(a+b)/2n,rad=abs(mid-a)>abs(b-mid)?abs(mid-a):abs(b-mid);let falling=fac(2*k)/fac(2*k-j);coeff+=ceil(rad*(2n*Rden)**BigInt(2*k)*falling,Rnum**BigInt(2*k)*2n**BigInt(j))}
let quadrature=q*243n*4n**BigInt(j);
let tail=ceil(S*12000000n*4n**BigInt(j)*7n**BigInt(2*K+2-j),fac(2*K+2-j));
errors.push({j,coefficient:String(coeff),quadrature:String(quadrature),tail:String(tail),total:String(coeff+quadrature+tail)});
}rows.push({K,errors});
}
let targets=[8n*10n**39n,15n*10n**40n,31n*10n**41n];const passes=row=>row.errors.every((z,i)=>BigInt(z.total)<targets[i]);if(!passes(rows[2])||passes(rows[0])||passes(rows[6]))throw Error("bound or red control");
return {scale:String(S),rows,selected:22,strictTargetsScaled:targets.map(String),controls:["degree 40 rejected at selected tolerances","degree 52 rejected at selected tolerances"]};
}
const fs=require('fs'),crypto=require('crypto');const raw=fs.readFileSync(process.argv[2]);const blob=crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex');if(blob!=='7fb3c4ede6ef62f379698484270d9e2631ca1ff9')throw Error('source Git blob');const d=JSON.parse(raw),out=polynomialAudit(d);d.momentResidualIntervals[0].reverse();let red=false;try{polynomialAudit(d)}catch(e){red=String(e).includes('reversed interval')}if(!red)throw Error('corrupt control');out.controls.push('reversed coefficient interval rejected');console.log(JSON.stringify(out,null,2));
