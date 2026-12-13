function auditG101B(){
 const ok=(p,s)=>{if(!p)throw Error(s)}, gcd=(a,b)=>b?gcd(b,a%b):a;
 const c={binaryWindows:0,zeroDifferenceWindows:0,twistedMasks:0,forcingRows:0,supportComparisons:0,clockWords:0,integerSignaturePairs:0,scalarChecks:0};
 const diff=(v,a)=>v.map((x,i)=>(i>=a?v[i-a]:2n*v[v.length+i-a])-x);
 const nz=v=>v.reduce((s,x)=>s+Number(x!==0n),0);
 for(let r=2;r<=9;r++)for(let n=0;n<2**(2*r-1);n++){
  let v=Array.from({length:2*r-1},(_,i)=>1+((n>>i)&1));const constant=v.every(x=>x===v[0]);
  for(let j=0;j<r;j++)v=v.slice(1).map((x,i)=>x-v[i]);
  c.binaryWindows++;
  if(v.every(x=>x===0)){ok(constant,"nonconstant zero window");c.zeroDifferenceWindows++;}
 }
 let seed=123456789;const random=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;};
 for(let m of [41,79,157,313,641])for(let a=1;a<=Math.min(12,Math.floor((m-1)/20));a++)for(let mode=0;mode<12;mode++){
  let B=Math.floor(0.435*m);let f=Array.from({length:m},(_,i)=>1n+(i>=1&&i<=B&&((mode===0)?false:(mode===1)?true:(mode===2)?i%2===0:(mode===3)?i%a===0:(random()>>>31)!==0)?1n:0n));
  let p=diff(f,a),dp=diff(p,1);
  for(let i=0;i<m;i++){ok(p[i]>=-1n&&p[i]<=1n&&dp[i]>=-2n&&dp[i]<=2n,"small forcing");c.forcingRows++;}
  let q=p;c.twistedMasks++;
  for(let r=2;r<=18&&2*r*a<m-B-1;r++){
   q=diff(q,a);ok(nz(p)<=(r-1)*nz(q),"support inequality");
   for(let i=0;i<m;i++)if(p[i]!==0n){let found=false;for(let j=0;j<r-1;j++)if(q[(i-j*a+m)%m]!==0n)found=true;ok(found,"pointwise witness");}
   c.supportComparisons++;
  }
 }
 for(let m=3;m<=100;m++)for(let k=Math.floor(1.5*m)+1;k<2*m;k++)if(gcd(m,k)===1){
  let h=2*m-k,d=Array.from({length:m},(_,i)=>i+h<m?2:1);
  for(let L of [1,2,3,5,13,m,m+2]){
   const set=new Set();for(let i=0;i<m;i++){let w="",j=i;for(let t=0;t<L;t++){w+=d[j];j=(j+h)%m;}set.add(w);}
   ok(set.size<=L+1,"clock complexity");c.clockWords++;
  }
 }
 for(let L=1;L<=10;L++)for(let n=0;n<128;n++){
  let ds=Array.from({length:L},(_,i)=>1+((n>>(i%7))&1)),qs=Array.from({length:L},(_,i)=>BigInt(((n+i*13)%3)-1));let D=ds.reduce((a,b)=>a+b,0);
  let v=BigInt(n)-60n,w=v+(1n<<BigInt(D));let A=v,B=w;
  // common affine maps kept as numerator with common dyadic denominator
  let den=1n;for(let i=0;i<L;i++){A=3n*A+den*qs[i];B=3n*B+den*qs[i];den<<=BigInt(ds[i]);}
  ok((B-A)/den===3n**BigInt(L),"suffix difference");c.integerSignaturePairs++;
 }
 const test=(x)=>{ok(x,"scalar");c.scalarChecks++};
 test(80n**3n<2n**19n);test(3n**12n>2n**19n);
 // ln2>69/100 by first two positive atanh terms, 2(1/3+1/81)=56/81
 test(5600n>69n*81n);
 test(12n*225n*606n*13984n===19n*16n*69n*80n*13635n);
 test(13635n*69n*80n+12n*606n*13984n<3n*13984n*69n*80n);
 test(349n*2n**15n>13984n*23n);
 test(12n*225n*(32768n+1n)+12n*19n*16n+19n*16n<10n*32768n*19n*16n);
 test(2n**15n*5120n<2n**30720n);
 return c;
}
console.log(JSON.stringify(auditG101B(),null,2));
