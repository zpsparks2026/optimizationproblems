// Exact Gram reserve verifier. Requires prior full matrix verification on same pinned source.
// No upstream source bytes are redistributed.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
function verifyGram(source) {
 const need=(ok,msg)=>{if(!ok)throw Error(msg)};
 const arr=name=>{
  const parts=[...source.matchAll(new RegExp("^def "+name+"_(\\d+) : .*? := (\\[[0-9a-fx,\\[\\] ]*\\])$","gm"))].sort((a,b)=>+a[1]-+b[1]);
  need(parts.length===7&&parts.every((a,i)=>+a[1]===i),"shards "+name);
  return parts.flatMap(a=>[...a[2].matchAll(/\[([0-9a-fx, ]+)\]/g)].map(b=>b[1].split(",").map(v=>BigInt(v.trim()))));
 };
 const N=91, O=1n<<29n;
 const P=arr("ResPos"), Q=arr("ResNeg"), Lu=arr("Lu");
 for(const [A,limit] of [[P,1n<<40n],[Q,1n<<40n],[Lu,1n<<30n]]) need(A.length===N&&A.every(r=>r.length===N&&r.every(v=>v>=0n&&v<limit)),"matrix shape/range");
 const L=Lu.map(r=>r.map(v=>v-O)),abs=x=>x<0n?-x:x;
 const mons=[];for(let n=0;n<=12;n++)for(let a=n;a>=0;a--)mons.push([a,n-a]);
 const index=(a,b)=>{const j=mons.findIndex(v=>v[0]===a&&v[1]===b);return j<0?N:j};
 const sw=mons.map(([a,b])=>index(b,a)), j0=mons.map(([a,b])=>index(a+1,b)),j1=mons.map(([a,b])=>index(a,b+1));
 const R=P.map((row,i)=>row.map((v,j)=>v-Q[i][j]-(i===j&&i<3?2n:0n)));
 for(let i=0;i<N;i++){need(Q[i][i]===0n,"Q diagonal");for(let j=0;j<N;j++)need(R[i][j]===R[j][i],"residual symmetry")}
 const m=R.map((row,i)=>row[i]-row.reduce((s,v,j)=>s+(i===j?0n:abs(v)),0n));
 const d=Array(N+1).fill(0n);
 for(let i=N-1;i>=0;i--){const a=m[i]+d[j0[i]],b=m[sw[i]]+d[j1[i]];d[i]=(a<b?a:b)-1n}
 need(d[0]===333104571737n&&d.slice(0,N).every((v,i)=>v===d[sw[i]]&&m[i]+d[j0[i]]-v>0n&&m[sw[i]]+d[j1[i]]-v>0n),"base reserve");
 const base=R.map((row,i)=>row.map((v,j)=>v+L[i].reduce((s,a,k)=>s+a*L[j][k],0n)));
 const make=(k,extra)=>d.map((v,i)=>i===N?0n:v+k*BigInt(13-mons[i][0]-mons[i][1])+(i===0?extra:0n));
 const mat=c=>base.map((r,i)=>r.map((v,j)=>v+(i===j?c[j0[i]]-c[i]:0n)));
 function pd(M,order){
  const A=order.map(i=>order.map(j=>M[i][j]));let prev=1n;
  for(let i=0;i<N;i++)for(let j=0;j<N;j++)if(A[i][j]!==A[j][i])return {pass:false,why:"asymmetry"};
  for(let h=0;h<N;h++){
   const p=A[h][h];if(p<=0n)return {pass:false,pivot:h};
   for(let i=h+1;i<N;i++)for(let j=i;j<N;j++){const z=A[i][j]*p-A[i][h]*A[j][h];need(z%prev===0n,"nonexact Bareiss division");A[j][i]=A[i][j]=z/prev}
   prev=p;
  }
  return {pass:true,pivots:N,det:prev};
 }
 const candidate=make(26000000000n,13789774057n);
 need(candidate[0]===684894345794n&&candidate[N]===0n&&candidate.slice(0,N).every((v,i)=>v===candidate[sw[i]]),"candidate");
 const order=Array.from({length:N},(_,i)=>i), M=mat(candidate);
 const a=pd(M,order),b=pd(M,order.slice().reverse());need(a.pass&&b.pass&&a.det===b.det,"positive definiteness or determinant agreement");
 const bad=pd(mat(make(27000000000n,1000000000n)),order);need(!bad.pass,"excess reserve negative control");
 const asymmetric=M.map(r=>r.slice());asymmetric[0][1]+=1n;need(!pd(asymmetric,order).pass,"asymmetry negative control");
 return {d0:String(candidate[0]),base_d0:String(d[0]),k:"26000000000",extra:"13789774057",pivots:a.pivots,reversePivots:b.pivots,determinant:String(a.det),negativeExcessPivot:bad.pivot,negativeAsymmetry:true};
}
const raw=readFileSync(process.argv[2]);
const blob=createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex');
if(blob!=='14c8dc685b8cbd5761ccee3fd08596d329bf0c1d')throw Error('wrong Git blob');
console.log(JSON.stringify(verifyGram(raw.toString('utf8')),null,2));
