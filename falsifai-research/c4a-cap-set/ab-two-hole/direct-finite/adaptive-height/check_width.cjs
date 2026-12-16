// Exact independent determinant-only width check; no native or full-cap witness claim.
function independentBridge(data){
  const G=BigInt(data.spectral_grid),C=131n, loss=2592n*C**6n+1n;
  let m=1n;
  return data.rows.map(row=>{
    const [a,b,c,d]=row.outer.matrix_grid.map(BigInt), A=G-a, delta=b*c-A*(G-d);
    if(!(a>0n&&b>0n&&c>0n&&d>0n&&A>0n&&delta>0n&&delta===BigInt(row.outer.det_margin)))throw Error("determinant premise");
    const h=G*G/delta+(G*G%delta===0n?0n:1n);
    let K=1n;while(K*a<b||K*c<A)K++;
    let t=0n;while((b<<t)<K*G)t++;
    const E=m*loss,n=2n*h*(E+t+1n)+1n, width=994n*n,old=BigInt(row.sufficient_dimension);
    const J2=[a*a+b*c,a*b+b*d,c*a+d*c,c*b+d*d];
    if(J2[0]*b+J2[1]*A<(G*G+delta)*b||J2[2]*b+J2[3]*A<(G*G+delta)*A||width>=old)throw Error("bridge");
    const result={target:row.target,seed_dimension:String(m),E:String(E),delta:String(delta),h:String(h),K:String(K),t:String(t),macro_count:String(n),width:String(width),reduction_floor:String(old/width)};
    m=width;return result;
  });
}
const fs=require('node:fs'),crypto=require('node:crypto');
const raw=fs.readFileSync(process.argv[2]);
if(crypto.createHash('sha256').update(raw).digest('hex')!=='fa91d2b5a30e310804f71b5ea316d31e0317b0834daf3a14de390ef66cb22807')throw Error('source digest');
console.log(JSON.stringify(independentBridge(JSON.parse(raw)),null,2));
