/* Original exact finite algebra regression; node check.js. Not kernel certification. */
function check(){
 const p=1009,M=5n*13n*17n*25n; const pairs=[[0,1,1],[3,4,5],[5,12,13],[8,15,17],[7,24,25],[1,0,1]];
 let seed=85; const rnd=()=>{seed=(1664525*seed+1013904223)>>>0;return seed};
 const mod=x=>((x%p)+p)%p; const pow=(a,k)=>{let v=1;while(k){if(k&1)v=mod(v*a);a=mod(a*a);k>>=1}return v}; const inv=a=>pow(a,p-2);
 const mm=x=>Number(x%BigInt(p)); const eq=(a,b)=>{if(a!==b)throw Error(`mismatch ${a} ${b}`)};
 const gram=(a,b)=>{const out=new Map;for(const x of a)for(const y of b)if(x.row===y.row){let u=x.word,v=y.word;let key;if(v.startsWith(u))key=v.length===u.length?"I":"+"+v.slice(u.length);else if(u.startsWith(v))key="-"+u.slice(v.length);else continue;out.set(key,mod((out.get(key)||0)+x.c*y.c))}return out};
 const ck=(m,v)=>{eq(m.get("I")||0,v);for(const [k,x] of m)if(k!=="I")eq(x,0)};
 let counts={cases:0,gram:0,cross:0,tail:0,power:0,negative:0};
 for(let n=2;n<=8;n++)for(let z=0;z<12;z++){
  const A=[],S=[],am=[],sm=[];for(let j=0;j<n-1;j++){const [a,s,d]=pairs[rnd()%pairs.length];A.push(BigInt(a)*(M/BigInt(d)));S.push(BigInt(s)*(M/BigInt(d)));am.push(mod(a*inv(d)));sm.push(mod(s*inv(d)))}
  let q=Array(n).fill(1n),den=1n,cols=Array.from({length:n},(_,j)=>[{row:j,word:"",c:1}]);
  let tail=Array(n).fill(0n);let t=1n,td=1n;for(let j=n-2;j>=0;j--){t*=S[j]*S[j];td*=M*M;tail[j]=td-t}
  for(let k=1;k<=n;k++){
   const next=cols.map(c=>c.flatMap(x=>x.row===n-1?[]:[{row:0,word:String(x.row)+x.word,c:mod(am[x.row]*x.c)},{row:x.row+1,word:x.word,c:mod(sm[x.row]*x.c)}].filter(y=>y.c!==0)));
   const nq=Array.from({length:n},(_,j)=>j===n-1?0n:A[j]*A[j]*q[0]+S[j]*S[j]*q[j+1]);const nd=den*M*M;
   for(let i=0;i<n;i++)for(let j=0;j<n;j++){ck(gram(next[i],next[j]),i===j?mod(mm(nq[i])*inv(mm(nd))):0);counts.gram++}
   if(k<n){const j=n-k-1;eq(q[0],den);eq(q[j+1],den);eq(nq[j],nd);
    for(let i=0;i<n;i++){ck(gram(next[i],cols[j+1]),i===j?sm[j]:0);counts.cross++}
    const tden=(M*M)**BigInt(n-1-(j+1));eq(nq[j+1]*tden,tail[j+1]*nd);counts.tail++;
   }
   if(k===n){for(let j=0;j<n;j++){const tden=(M*M)**BigInt(n-1-j);if(nq[j]*tden>tail[j]*nd)throw Error("tail bound");counts.power++}eq(nq[0]*(M*M)**BigInt(n-1),tail[0]*nd)}
   cols=next;q=nq;den=nd;
  }
  counts.cases++;
 }
 // Deliberately reuse an isometry in two columns: cross Gram no longer zero.
 for(let i=1;i<=20;i++){const a=[{row:0,word:"0",c:i}],b=[{row:0,word:"0",c:i+1}];if((gram(a,b).get("I")||0)===0)throw Error("bad control accepted");counts.negative++}
 return counts;
}
console.log(JSON.stringify(check()));
