function verify(){
 const check=(p,m)=>{if(!p)throw Error(m)};
 function det(A){if(!A.length)return 1n;let s=0n;for(let j=0;j<A.length;j++)s+=(j%2?-1n:1n)*A[0][j]*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j)));return s}
 function test(A,rank){let minrank=0,n=0;for(let m=1;m<(1<<A.length);m++){const I=A.map((_,i)=>i).filter(i=>m>>i&1),d=det(I.map(i=>I.map(j=>A[i][j])));check(d>=0n,"PSD");if(d>0n)minrank=Math.max(minrank,I.length);n++}check(minrank===rank,"rank");return {rank:minrank,principal_minors:n}}
 let min=1000n;for(const s of [-1n,5n])for(const t of [-1n,5n])for(const c of [-1n,5n]){const v=det([[10n,s,t],[s,10n,c],[t,c,10n]]);if(v<min)min=v}check(min===440n,"corner");
 // sqrt(48)>69/10, and (sqrt(48)+11/50)^2>51.
 check(69n*69n<48n*100n,"sqrt lower");check(48n*2500n+2n*345n*11n+121n>51n*2500n,"sqrt difference");
 check(9n*3n>25n,"a<.6");
 // loss=(3/5*11/100*11/50 + 11/20*(11/50)^2/4)/(11/25)=77/1600
 // numerator=363/25000+1331/200000=4235/200000.
 check(363n*8n+1331n===4235n,"loss numerator");check(4235n*25n*1600n===77n*200000n*11n,"loss");
 check(10n*27200n-77n*17n*17n-13600n*17n===1091n*17n,"margin");
 // high polynomial at c=1/20: -2+44/20+64/(3*400)>0
 check(-2n*1200n+44n*60n+64n>0n,"high polynomial");
 // Rationally scaled equality Gram, and rank-six counterexample (scale 150).
 const W=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>i===j?(i<3?6n:2n):i<3&&j<3?3n:i>=3&&j>=3?(Math.abs(i-j)===2?0n:1n):-2n));
 const Z=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>i===j?150n:i<3&&j<3?75n:i>=3&&j>=3?58n:-90n));
 let checks=0;for(let s=-2n;s<=10n;s++)for(let t=-2n;t<=10n;t++)for(let c=-2n;c<=10n;c++){
  const G=[[20n,s,t],[s,20n,c],[t,c,20n]];
  const H=[[400n-c*c,t*c-20n*s,s*c-20n*t],[t*c-20n*s,400n-t*t,s*t-20n*c],[s*c-20n*t,s*t-20n*c,400n-s*s]];
  const d=det(G);for(let i=0;i<3;i++)for(let j=0;j<3;j++){check(G[i].reduce((v,g,k)=>v+g*H[k][j],0n)===(i===j?d:0n),"adj");checks++}
  const r=[(20n-c)*(20n+c-s-t),(20n-t)*(20n+t-s-c),(20n-s)*(20n+s-t-c)];
  for(let i=0;i<3;i++){check(H[i].reduce((v,g)=>v+g,0n)===r[i],"row sum");checks++}
 }
 return {min_det:"11/25",loss:"77/1600",strict_margin:"1091/27200",adjugate_checks:checks,equality:test(W,5),dimension_control:test(Z,6)};
}
console.log(JSON.stringify(verify(),null,2));
