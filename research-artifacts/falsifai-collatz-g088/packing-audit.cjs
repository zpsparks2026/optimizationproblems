function packingAudit(){
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a},ck=(x,s)=>{if(!x)throw Error(s)};
 const C={clocks:0,masks:0,physicalMasks:0,strictPositiveSignals:0,physicalStrictSignals:0,anchorWindows:0,repeatClasses:0,twoSidedRepeatClasses:0,repeatPairs:0,localPackingChecks:0,zeroWindows:0,twoSidedZeroWindows:0,zeroCapacityChecks:0,relaxedIntegerControls:0};let repeat=null,zero=null;
 function test(H,D,E,m,k,rho,d,label){
  if(!H.every((x,j)=>x>0n&&(j===0||H[j-1]>x)))return;
  C.strictPositiveSignals++;if(label.phys)C.physicalStrictSignals++;
  let pred=Array(m);rho.forEach((r,j)=>pred[r]=j);
  for(let a=0;a<=Math.min(5,m);a++)for(let b=0;b<=Math.min(5,m);b++){
   if(a+b===0)continue;
   const classes=new Map();let Z=0,M0=3n**BigInt(a)*2n**BigInt(Math.floor(b*k/m));
   for(let j=0;j<m;j++){
    let u=j;for(let t=0;t<a;t++)u=pred[u];let key=[],allzero=true,K=0;
    for(let t=0;t<a+b;t++){key.push(d[u]+":"+E[u].toString());if(E[u]!==0n)allzero=false;if(t>=a)K+=d[u];u=rho[u]}
    C.anchorWindows++;let M=3n**BigInt(a)*2n**BigInt(K);ck(M%M0===0n,"uniform modulus");
    if(allzero){Z++;C.zeroWindows++;if(a&&b)C.twoSidedZeroWindows++;ck(H[j]%M===0n,"zero congruence");if(!zero&&a&&b)zero={...label,a,b,j,H:String(H[j]),M:String(M)}}
    let id=key.join("|");if(!classes.has(id))classes.set(id,{js:[],M});classes.get(id).js.push(j);ck(classes.get(id).M===M,"same clock modulus");
   }
   ck(BigInt(Z)*M0<=H[0],"zero packing");C.zeroCapacityChecks++;
   for(let {js,M} of classes.values())if(js.length>1){
    C.repeatClasses++;if(a&&b)C.twoSidedRepeatClasses++;
    for(let z=1;z<js.length;z++){ck((H[js[z-1]]-H[js[z]])%M===0n,"repeat residue");C.repeatPairs++}
    ck(BigInt(js.length-1)*M<=H[js[0]]-H[js[js.length-1]],"local packing");C.localPackingChecks++;
    if(!repeat&&a&&b)repeat={...label,a,b,js,M:String(M),H:js.map(j=>String(H[j]))};
   }
  }
 }
 const V=(x,l)=>x.map((_,j)=>(j<l?2n:1n)*x[(j-l+x.length)%x.length]);const de=(x,l)=>V(x,l).map((z,j)=>z-x[j]);
 for(let m=2;m<=11;m++)for(let k=m+1;k<2*m;k++){
  let D=2n**BigInt(k)-3n**BigInt(m),s=2*m-k;if(D<=0n||gcd(BigInt(m),BigInt(s))!==1n)continue;C.clocks++;
  let rho=Array.from({length:m},(_,j)=>(j+s)%m),d=rho.map((r,j)=>(k+r-j)/m);
  for(let mask=0;mask<(1<<m);mask++){
   C.masks++;let e=Array.from({length:m},(_,j)=>(mask>>j)&1),f=e.map(x=>1n+BigInt(x)),phys=e.every((x,j)=>d[j]+e[rho[j]]-x>=1);
   if(phys)C.physicalMasks++;
   let P=0n,K=0,j=0;for(let t=0;t<m;t++){P=3n*P+2n**BigInt(K)*f[j];K+=d[j];j=rho[j]}
   let Y=Array(m);Y[0]=P;j=0;for(let t=0;t<m;t++){let w=3n*Y[j]+D*f[j],z=2n**BigInt(d[j]);ck(w%z===0n,"literal recurrence");let jj=rho[j];if(jj===0)ck(w/z===P,"cycle");else Y[jj]=w/z;j=jj}
   for(let l=1;l<m;l++){let H=de(de(Y,l),l);if(!H.every((x,j)=>x>0n&&(j===0||H[j-1]>x)))continue;
    let g=D;for(let v of H)g=gcd(g,v);H=H.map(v=>v/g);let den=D/g,E=de(de(f,l),l);
    ck(H.every((v,j)=>2n**BigInt(d[j])*H[rho[j]]===3n*v+den*E[j]),"second recurrence");
    test(H,den,E,m,k,rho,d,{m,k,l,mask,phys,den:String(den)});
   }
  }
 }
 // G087C known relaxed integer positive ordered control. Not binary.
 {const m=5,k=8,rho=[2,3,4,0,1],d=[2,2,2,1,1],H=[11n,10n,8n,7n,6n],E=[-1n,-2n,0n,1n,2n];test(H,1n,E,m,k,rho,d,{m,k,l:1,phys:false,relaxed:true});C.relaxedIntegerControls++}
 ck(C.physicalStrictSignals>0&&C.repeatClasses>0&&C.zeroWindows>0,"nonvacuity");
 return {counts:C,repeat,zero,limitation:"Small clocks do not meet exceptional-rate geometry. Packing uses exact integer-scaled states and actual diameter, not extrapolated G087B estimates."}
}
console.log(JSON.stringify(packingAudit(),null,2));
