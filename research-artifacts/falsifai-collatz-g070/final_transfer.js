function finalTransfer(){
 const ck=(x,s)=>{if(!x)throw Error(s)};
 const Q=24727n,c=4353n,N=32768n,W=2048n,E=16n;
 ck((16n*16384n+40000n)*W<40000n*16384n,"sparse exponent");
 ck(N<40000n,"finite range b=0");
 const d=N*Q*W,slope=8n*d-45n*(d/N+c*d/Q+d/W),inter=45n*((21n+E)*d+c*d/Q+d/W);
 ck(slope>0n&&slope*N>inter,"tail");
 ck(2n*40001n<100000n,"cycle majority");
 // With D=2B and B>12n, a good start count D-n-40001D/100000 exceeds B.
 ck(12n*(100000n-2n*40001n)>100000n,"distinct path");
 let samples=[];
 for(let n of [68,32767,32768,39998,39999,40000,79999,399999,3999999]){
 let m=BigInt(n+1),b=Math.floor((n+1)/40000),a=1n,z=1n;for(let j=1;j<=b;j++){a=a*(m-BigInt(j-1))*2n/BigInt(j);z+=a}
 ck(z**W<2n**m,"sparse exact "+n);samples.push({n,b,bits:z.toString(2).length})}
 const n=71, q=n+1;
 let v=Array.from({length:q},(_,i)=>15601*i%24727).sort((a,b)=>a-b),z=v.concat(v.map(x=>x+24727)),M=0;
 for(let i=0;i<q;i++){let j=i;while(j<i+q&&z[j]-z[i]<4353)j++;M=Math.max(M,j-i)}
 const B=6n*BigInt(2*n+3)*2n**BigInt(M),D=2n*B,high=(D-B-BigInt(n)+BigInt(q)-1n)/BigInt(q);
 ck(M===14&&D===28508160n&&high===197973n,"octave check");
 return {scope:"supplementary exact local arithmetic only; no native receipt",maskDenominator:40000,maskExponent:"1/2048",shortcutDensity:"1/100000",ordinaryDensity:"1/200000",tail:{den:d.toString(),slope:slope.toString(),intercept:inter.toString(),firstMargin:(slope*N-inter).toString()},samples,example:{n,M,B:B.toString(),shortcutDeadline:D.toString(),ordinaryDeadline:(2n*D).toString(),distinctHighEvenAtLeast:high.toString()}}
}
console.log(JSON.stringify(finalTransfer(),null,2));
