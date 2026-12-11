function verify(raw, given=null) {
 const Q=1000000000000000n,R=415037499278844n,S=1n<<256n, A=97n, B=20n, P=347n, D=500n;
 const assert=(b,m)=>{if(!b)throw Error(m)};
 function lg(a,b){let v=a-b,w=a+b,l=2n*S*v/w,h=(2n*S*v+w-1n)/w,L=0n,U=0n,i=1n;while(h>2n){L+=l;U+=h;l=l*v*v*i/(w*w*(i+2n));h=(h*v*v*i+w*w*(i+2n)-1n)/(w*w*(i+2n));i+=2n;}return [L,U+3n]}
 const l2=lg(2n,1n),l32=lg(3n,2n),lA=lg(A,3n*B);
 let w=[[0n,1n,0n,0n],[0n,1n,0n,0n]];
 for(let i=2;i<=68;i++){let z=[[0n,0n,0n,0n],[0n,0n,0n,0n]];for(let k=0;k<2;k++)for(let j=1;j<=(k===0?2:3);j++){z[1-k][1]+=w[k][j];if(j<(k===0?2:3))z[k][j+1]+=w[k][j]}w=z}
 const C=w.flat().reduce((x,y)=>x+y,0n),two69=1n<<69n,two39=1n<<39n;
 assert(C===24589469950191200n,"word count");
 assert(A*16n<81n*B&&3n*l2[0]>2n*S,"amplitude and log");
 assert(D*(B*two69*lA[1]+A*C*l2[0])<P*B*two69*l2[0],"span");
 assert((Q-R-1n)*l2[1]<Q*l32[0]&&Q*l32[1]<(Q-R+1n)*l2[0]&&two69>Q,"rotation");
 assert(200n*(Q-R+2n)<117n*Q&&2n*(R+2n)<Q,"d=1 disjoint");
 const pts=Array.from({length:41},(_,i)=>BigInt(i)*R%Q).sort((x,y)=>x<y?-1:x>y?1:0);
 const gaps=pts.map((x,i)=>i===40?Q-x+pts[0]:pts[i+1]-x);
 const mg=gaps.reduce((x,y)=>x>y?x:y),ng=gaps.reduce((x,y)=>x<y?x:y);
 assert(ng>160n&&10000n*(mg+160n)<361n*Q,"grid");
 assert(1000n*(2n*A*361n*two39+9n*B*10000n)<39n*9n*B*10000n*two39,"diameter");
 assert(4n**5n>4n*3n**5n,"pair saving");
 const a0=Number(R)/Number(Q),beta=Number(P)/Number(D),mod=x=>((x%1)+1)%1;
 function exactCell(j,b,L,lo,hi){
  lo=BigInt(lo);hi=BigInt(hi);
  if(!(0n<=lo&&lo<hi&&hi<=Q))return null;
  let n=0,rr=0,prev=null,trace=[];
  for(let t=0;t<=L;t++){
   let low=lo+BigInt(t)*(R-2n),high=hi+BigInt(t)*(R+2n);
   let k=low/Q;if(high/Q!==k)return null;
   low-=k*Q;high-=k*Q;
   let e=high*D<P*Q?1:low*D>=P*Q?0:-1;
   if(e<0)return null;
   if(prev!==null&&k-prev.k===1n&&prev.e===1&&e===1)rr++;
   if(prev!==null&&!(k-prev.k===0n||k-prev.k===1n))return null;
   n+=e;trace.push([e,k.toString()]);prev={e,k};
  }
  if(n<2*rr)return null;
  const wid=hi-lo;
  const target=1n<<BigInt(b);
  const diamOk=target*(2n*A*wid*two39+9n*B*Q)<2n*3n**BigInt(L)*9n*B*Q*two39;
  const capacity=(1n<<BigInt(n-2*rr))*3n**BigInt(rr);
  const countOk=wid*(1n<<BigInt(j))>Q*(capacity+1n);
  if(!(diamOk&&countOk))return null;
  return {j,b,L,lo:lo.toString(),hi:hi.toString(),n,r:rr,capacity:capacity.toString(),min_rank_count:((wid*(1n<<BigInt(j))-1n)/Q).toString(),trace};
 }
 let j=36,rows=0,global=0,local=[],fail=[],minSlack=Infinity,minEll=Infinity,negative=0;
 for(const tok of raw.trim().split(/\s+/)){
  const [us,id,kind,bs]=tok.split(":"),u=+us,b=+bs;
  assert(j<u&&u<=32768&&b-u>=39&&["s","t","f"].includes(kind),"band");
  const target=1n<<BigInt(b);
  let ell=Math.max(1,Math.floor((b+Math.log2(39/2000))/Math.log2(3)));
  while(2000n*3n**BigInt(ell)<=39n*target)ell++;
  while(ell>1&&2000n*3n**BigInt(ell-1)>39n*target)ell--;
  assert(ell>=40&&2000n*3n**BigInt(ell-1)<=39n*target,"minimal modulus");
  minEll=Math.min(minEll,ell);
  const N=ell+1,e=2500*j-1626*N-110;
  assert(2500n*BigInt(N)<(1n<<BigInt(j)),"rounding");
  const bits=(BigInt(2*N)**2500n).toString(2).length;
  if(e>0&&bits<=e){global++;minSlack=Math.min(minSlack,e-bits);}
  else{
   let best=null,bestMargin=-Infinity;
   if(given){const z=given.find(x=>x.j===j);if(z)best=exactCell(j,b,z.L,z.lo,z.hi);}
   else for(let L=ell-4;L<=ell+1;L++){
    let cuts=[0,1];for(let t=0;t<=L;t++){cuts.push(mod(-t*a0),mod(beta-t*a0));}
    cuts.sort((a,b)=>a-b);
    for(let i=1;i<cuts.length;i++){
     const lo=BigInt(Math.ceil(cuts[i-1]*1e9)+100)*1000000n,hi=BigInt(Math.floor(cuts[i]*1e9)-100)*1000000n;
     const z=exactCell(j,b,L,lo,hi);if(z){let margin=j+Math.log2(Number(hi-lo)/Number(Q))-z.n+z.r*Math.log2(4/3);if(margin>bestMargin){best=z;bestMargin=margin;}}
    }
   }
   if(!best)fail.push({j,u,b,ell});
   else{const bad=exactCell(j,b,best.L,best.lo,best.lo);assert(bad===null,"zero interval control");negative++;local.push(best)}
  }
  j=u;rows++;
 }
 assert(j===32768&&rows===179&&fail.length===0,"failed bands "+JSON.stringify(fail));
 return {rows,global,local:local.map(({trace,...x})=>x),minSlack,minEll,negative,word_count:C.toString()};
}
const fs=require('fs');const raw=fs.readFileSync(process.argv[2],'utf8');const given=JSON.parse(fs.readFileSync(process.argv[3],'utf8')).local;console.log(JSON.stringify(verify(raw,given),null,2));
