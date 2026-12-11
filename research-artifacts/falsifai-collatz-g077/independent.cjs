function independent(raw,cert){
 const fail=m=>{throw Error(m)},a=(x,m)=>{if(!x)fail(m)},Q=10n**15n,R=415037499278844n,F=10n**70n;
 // Each atanh series term independently rounded; bound omitted tail by a geometric series.
 function log(p,q){const v=p-q,w=p+q;let L=0n,U=0n;for(let i=0;i<100;i++){let t=BigInt(2*i+1),num=2n*F*v**t,den=t*w**t;L+=num/den;U+=(num+den-1n)/den;}const n=201n,num=2n*F*v**n*w*w,den=n*w**n*(w*w-v*v);return [L,U+(num+den-1n)/den];}
 const l2=log(2n,1n),l32=log(3n,2n),la=log(97n,60n);
 let words=Array.from({length:69},()=>[0n,0n]);words[0]=[1n,1n];
 for(let i=1;i<=68;i++){for(let k=1;k<=2&&k<=i;k++)words[i][0]+=words[i-k][1];for(let k=1;k<=3&&k<=i;k++)words[i][1]+=words[i-k][0];}
 const C=words[68][0]+words[68][1],T=2n**69n,B=2n**39n;
 a(C===24589469950191200n,"C");
 a(500n*(20n*T*la[1]+97n*C*l2[0])<347n*20n*T*l2[0],"span");
 a((Q-R-1n)*l2[1]<Q*l32[0]&&Q*l32[1]<(Q-R+1n)*l2[0]&&T>Q,"alpha");
 a(200n*(Q-R+2n)<117n*Q&&2n*(R+2n)<Q,"clock");
 a(97n*16n<81n*20n&&3n*l2[0]>2n*F,"physical");
 let grid=[];for(let i=0;i<=40;i++)grid.push(BigInt(i)*R%Q);
 grid.sort((x,y)=>x<y?-1:x>y?1:0);grid.push(Q);
 for(let i=1;i<grid.length;i++)a(10000n*(grid[i]-grid[i-1]+160n)<361n*Q&&grid[i]-grid[i-1]>160n,"grid");
 a(1000n*(194n*361n*B+180n*10000n)<39n*180n*10000n*B,"diameter");
 a(4n**5n>4n*3n**5n,"saving");
 let j=36,ordinary=0,local=0,steps=0,neg=0,seen=new Set();
 function checkCell(row,j,b,mut=null){
  let L=row.L,lo=BigInt(row.lo),hi=BigInt(row.hi);
  if(mut==="modulus")L=1;
  if(mut==="width")hi=lo;
  if(mut==="cut")lo=0n;
  if(lo<0n||hi>Q||lo>=hi)return false;
  let marks=[],wrap=[];
  // Independently unfold endpoints by subtracting Q each step.
  let x=lo,y=hi;
  for(let t=0;t<=L;t++){
   if(x<0n||y>=Q||x>y)return false;
   if(y*500n<347n*Q)marks.push(1);
   else if(x*500n>=347n*Q)marks.push(0);
   else return false;
   if(t===L)break;
   x+=R-2n;y+=R+2n;
   if(x>=Q){x-=Q;y-=Q;wrap.push(1)}
   else if(y<Q)wrap.push(0);
   else return false;
  }
  let p=0,used=new Set();
  for(let i=0;i<L;i++)if(wrap[i]&&marks[i]&&marks[i+1]){if(used.has(i)||used.has(i+1))return false;used.add(i);used.add(i+1);p++;}
  const n=marks.reduce((a,b)=>a+b,0);
  let cap=3n**BigInt(p)*2n**BigInt(n-2*p);
  const dia=(194n*(hi-lo)*B+180n*Q)*2n**BigInt(b);
  if(dia>=2n*3n**BigInt(L)*180n*Q*B ||(hi-lo)*2n**BigInt(j)<=Q*(cap+1n))return false;
  if(n!==row.n||p!==row.r||cap.toString()!==row.capacity)return false;
  steps+=marks.length;
  return true;
 }
 for(const tok of raw.trim().split(/\s+/)){
  const [u0,id,kind,b0]=tok.split(":"),u=Number(u0),b=Number(b0);
  a(j<u&&b-u>=39,"coverage");
  const t=39n*2n**BigInt(b);
  let lo=0,hi=b+1;while(hi-lo>1){let mid=(hi+lo)>>1;if(2000n*3n**BigInt(mid)>t)hi=mid;else lo=mid;}
  const N=hi+1,ex=2500*j-1626*N-110;
  a(2500n*BigInt(N)<2n**BigInt(j)&&hi>=40,"height");
  let pow=BigInt(2*N)**2500n;
  if(ex>0&&pow.toString(2).length<=ex)ordinary++;
  else{
   const row=cert.local.find(x=>x.j===j);a(row&&row.b===b&&checkCell(row,j,b),"local "+j);
   seen.add(j);local++;
   for(const mut of ["modulus","width","cut"]){a(!checkCell(row,j,b,mut),"mut "+mut);neg++}
  }j=u;
 }
 a(j===32768&&ordinary===172&&local===7&&seen.size===cert.local.length,"end");
 return {bands:ordinary+local,global:ordinary,local,local_trace_steps:steps,rejected_mutations:neg,word_count:C.toString()};
}
const fs=require('fs'); console.log(JSON.stringify(independent(fs.readFileSync(process.argv[2],'utf8'),JSON.parse(fs.readFileSync(process.argv[3],'utf8'))),null,2));
