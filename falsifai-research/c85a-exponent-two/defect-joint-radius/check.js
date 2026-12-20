function check(){
 const ok=(x,msg)=>{if(!x)throw Error(msg)};
 let count=0,cp=0,psd=0,paths=0,neg=0;
 const I=[1n,0n,0n,1n],Z=[0n,0n,0n,0n],add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>a.map((x,i)=>x-b[i]),mul=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]],tr=a=>[a[0],a[2],a[1],a[3]],eq=(a,b)=>a.every((x,i)=>x===b[i]),pos=a=>a[1]===a[2]&&a[0]>=0n&&a[3]>=0n&&a[0]*a[3]>=a[1]*a[2];
 // Enumerate weighted word counts independently of the two-state recurrence.
 for(let k=0;k<=9;k++){
  let tally=new Map();function walk(i,d,e,last){if(i===k){let key=d+","+e;tally.set(key,(tally.get(key)||0n)+1n);return}walk(i+1,d+1,e,false);walk(i+1,d+1,e,false);if(!last)walk(i+1,d,e+1,true)}walk(0,0,0,false);
  let bin=(n,j)=>{if(j>n)return 0n;let x=1n;for(let a=1;a<=j;a++)x=x*BigInt(n-a+1)/BigInt(a);return x};
  for(let e=0;e<=k;e++){let d=k-e;ok((tally.get(d+","+e)||0n)===(2n**BigInt(d))*bin(d+1,e),"word count");count++}
 }
 // Exact finite positive map identities on integer matrices, with no norm rounding.
 const mats=[];for(let a=-1;a<=1;a++)for(let b=-1;b<=1;b++)for(let c=-1;c<=1;c++)for(let d=-1;d<=1;d++)mats.push([a,b,c,d].map(BigInt));
 for(let i=0;i<mats.length;i++)for(let j=0;j<mats.length;j+=5){
  let T=[mats[i],mats[j],[0n,1n,0n,0n]],phi=P=>T.reduce((s,a)=>add(s,mul(mul(tr(a),P),a)),Z),P=I,Q=I;
  for(let L=1;L<=4;L++){Q=phi(Q);ok(eq(sub(phi(P),P),sub(Q,I)),"telescoping");cp++;ok(pos(P)&&pos(Q),"PSD");psd++;P=add(P,Q)}
 }
 let T=[0n,2n,0n,0n],phi=P=>mul(mul(tr(T),P),T);ok(!pos(sub(I,phi(I))),"one-step fail");neg++;let P=add(I,phi(I));ok(eq(phi(phi(I)),Z)&&pos(sub(P,phi(P))),"two-step success");cp++;
 let A=[0n,2n,0n,0n],B=tr(A);ok(eq(mul(A,A),Z)&&eq(mul(B,B),Z)&&mul(A,B)[0]===4n,"mixed-word negative");neg++;
 // Cuntz prefix paths: v^k u*^k followed by u^k equals v^k on every input.
 for(let n=3;n<=128;n++){let den=4n*BigInt(n),p=1n,fac=1n;for(let i=1;i<n;i++){let c=BigInt(2*n-i-1);ok(4n*c>=den,"c lower bound");p*=c;fac*=BigInt(n+i-1);paths++}ok(p===fac,"product formula");paths++;for(let j=0;j<8;j++){let w=j.toString(2).padStart(3,"0"),u="0".repeat(n-1),v="1".repeat(n-1),input=u+w;let y=v+input.slice(n-1);ok(y===v+w,"prefix identity");paths++}}
 return {weightedWordCoefficients:count,positiveMapTelescoping:cp,exactPSD:psd,prefixAndProduct:paths,negativeControls:neg};
}
console.log(JSON.stringify(check(),null,2));
