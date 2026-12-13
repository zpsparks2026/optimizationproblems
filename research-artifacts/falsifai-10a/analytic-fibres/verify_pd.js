function exactFibrePD(raw){
 const fail=(b,s)=>{if(!b)throw Error(s)};
 const read=(s)=>{let m=String(s).match(/^(-?)(\d+)(?:\.(\d+))?(?:[eE]([+-]?\d+))?$/);fail(m,"decimal token");let f=m[3]||"",n=BigInt(m[2]+f)*(m[1]?-1n:1n),d=f.length-Number(m[4]||0);fail(Number.isSafeInteger(d)&&Math.abs(d)<=1000,"exponent");if(d<0){n*=10n**BigInt(-d);d=0}return {n,d}};
 // Preserve original numeric lexemes, including numbers inside nested rows. Quoted strings are not changed.
 let j=JSON.parse(raw.replace(/"(?:\\.|[^"\\])*"|-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?/g,x=>x[0]==='"'?x:JSON.stringify(x)));
 fail(j.D==="21"&&j.rows.length===35,"source shape");let out=[],minPivot=null,total=0;
 function cmp(a,b){return a[0]*b[1]-b[0]*a[1]}
 function block(B){fail(B.length===11&&B.every(r=>r.length===11),"block dimension");let a=B.map(r=>r.map(read)),d=Math.max(...a.flat().map(x=>x.d)),scale=10n**BigInt(d),A=a.map(r=>r.map(x=>x.n*10n**BigInt(d-x.d)));
  fail(A.every((r,i)=>r.every((x,k)=>x===A[k][i])),"symmetry");
  let prev=1n,lo=null,divs=0;
  for(let k=0;k<11;k++){let p=A[k][k];fail(p>0n,"nonpositive leading minor");let f=[p,prev*scale];if(lo===null||cmp(f,lo)<0n)lo=f;if(minPivot===null||cmp(f,minPivot)<0n)minPivot=f;total++;
   for(let i=k+1;i<11;i++)for(let l=k+1;l<11;l++){let v=A[i][l]*p-A[i][k]*A[k][l];fail(v%prev===0n,"nonexact Bareiss division");A[i][l]=v/prev;divs++}
   prev=p;
  }return {scaleDigits:d,leadingMinors:11,exactDivisions:divs,minLDLPivotLowerFloor1e18:String(lo[0]*10n**18n/lo[1])};
 }
 for(let i=0;i<35;i++){let b=j.rows[i].matrices;fail(b.length===4,"four blocks");out.push({row:i,blocks:b.map(block)})}
 return {rows:35,blocks:140,leadingMinors:total,exactDivisions:out.reduce((n,r)=>n+r.blocks.reduce((s,b)=>s+b.exactDivisions,0),0),minimumBlockLDLPivotLowerFloor1e18:String(minPivot[0]*10n**18n/minPivot[1]),results:out,scope:"All exact decimal H-even, H-odd, K-even, K-odd source blocks SPD. Hence original 44-dimensional M SPD by invertible congruence; no Gaussian or graph replay."}
}
if(typeof require==='function'&&require.main===module){console.log(JSON.stringify(exactFibrePD(require('fs').readFileSync(process.argv[2],'utf8')),null,2));}
