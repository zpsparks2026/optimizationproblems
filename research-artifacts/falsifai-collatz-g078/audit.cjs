function audit(){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const val=(n,p)=>{if(n===0n)throw Error("zero");let z=0;while(n%p===0n){n/=p;z++}return z};
 const ck=(v,s)=>{if(!v)throw Error(s)};
 let ct={slopes:0,masks:0,physical:0,edges:0,seams:0,zeroRuns:0,compressed:0,positiveGapCycles:0,nonpositiveGapCycles:0,unscaledSeamFailures:0,wrongClockFailures:0,wrongSignFailures:0,inverse:0,coreChecks:0,intermediate:0};let sample=null;
 for(let m=2;m<=15;m++)for(let k=m+1;k<2*m;k++){
  if(gcd(m,k)!==1)continue;
  let den=2n**BigInt(k)-3n**BigInt(m);if(den<=0n)continue;
  ct.slopes++;
  let s=2*m-k, rho=i=>(i+s)%m, d=Array.from({length:m},(_,i)=>(k+rho(i)-i)/m), lim=Math.min(m-1,Math.ceil(7*m/10));
  for(let mask=0;mask<2**(lim-1);mask++){
   ct.masks++;let e=Array.from({length:m},(_,i)=>i>0&&i<lim?((mask>>(i-1))&1):0);
   if(e.some((v,i)=>d[i]+e[rho(i)]-v<1))continue;
   ct.physical++;let Y=Array(m),num=0n,pow2=1n,i=0;
   for(let t=0;t<m;t++){num=3n*num+pow2*(1n<<BigInt(e[i]));pow2<<=BigInt(d[i]);i=rho(i)}
   Y[0]=num;i=0;
   for(let t=0;t<m;t++){let j=rho(i),v=3n*Y[i]+den*(1n<<BigInt(e[i])),q=1n<<BigInt(d[i]);ck(v%q===0n,"lift integral");let y=v/q;if(j===0){ck(y===Y[0],"return")}else Y[j]=y;i=j}
   ck(Y.every((y,i)=>val(y,2n)===e[i]),"lift parity");
   let G=Y.map((y,i)=>(i===m-1?2n:1n)*y-Y[(i+1)%m]), eps=e.map((v,i)=>i===m-1?1:v-e[(i+1)%m]);
   ck(eps.reduce((a,b)=>a+b,0)===1,"sign net");
   const ylast=G.reduce((a,b)=>a+b,0n);
   for(let j=0;j<m;j++){ck(ylast+G.slice(j,m-1).reduce((a,b)=>a+b,0n)===Y[j],"integer inverse");ct.inverse++}
   if(G.every(g=>g>0n))ct.positiveGapCycles++;else ct.nonpositiveGapCycles++;
   for(i=0;i<m;i++){
    let c=d[(i+1)%m],j=rho(i);ct.edges++;
    if(i===m-1||j===m-1)ct.seams++;
    ck(G[i]!==0n&&((G[i]%2n!==0n)===(eps[i]!==0)),"gap parity");
    ck((1n<<BigInt(c))*G[j]===3n*G[i]+den*BigInt(eps[i]),"edge");
    if((1n<<BigInt(d[i]))*G[j]!==3n*G[i]+den*BigInt(eps[i]))ct.wrongClockFailures++;
    if((1n<<BigInt(c))*G[j]!==3n*G[i]-den*BigInt(eps[i]))ct.wrongSignFailures++;
    if(i===m-1&&Y[i]-Y[0]!==G[i])ct.unscaledSeamFailures++;
    if(eps[i]===0)continue;
    let t=0,jj=j,S=c,trace=[];while(eps[jj]===0){trace.push(jj);t++;S+=d[(jj+1)%m];jj=rho(jj);ck(t<m,"loop")}
    const n=3n*G[i]+den*BigInt(eps[i]);
    ck(val(n,2n)===S&&val(G[jj],3n)===t&&G[jj]*(1n<<BigInt(S))===3n**BigInt(t)*n,"compressed");
    ck(Math.abs(m*S-(t+1)*k)<m,"clock sum");ct.compressed++;ct.zeroRuns+=t;
    const core=z=>z/(2n**BigInt(val(z,2n))*3n**BigInt(val(z,3n)));
    ck(core(G[jj])===n/(1n<<BigInt(S)),"compressed core");ct.coreChecks++;
    for(let a=0;a<trace.length;a++){let z=trace[a],future=trace.slice(a).reduce((v,h)=>v+d[(h+1)%m],0);ck(val(G[z],3n)===a&&val(G[z],2n)===future&&core(G[z])===core(G[jj]),"intermediate");ct.intermediate++}
   }
   if(G.every(g=>g>0n)&&sample===null)sample={m,k,mask,den:den.toString(),G:G.map(String),eps};
  }
 }
 let stats={slopes:0,patterns:0,net:0,integer:0,positive:0,narrow:0,alternating:0},examples=[];
 for(let m=2;m<=11;m++)for(let k=m+1;k<2*m;k++){
  if(gcd(m,k)!==1)continue;
  let D=2n**BigInt(k)-3n**BigInt(m);if(D<=0n)continue;stats.slopes++;
  const s=2*m-k,rho=i=>(i+s)%m,c=Array.from({length:m},(_,i)=>(k+rho((i+1)%m)-(i+1)%m)/m);
  let idx=[],coeff=[],i=0,p=1n;for(let t=0;t<m;t++){idx.push(i);coeff.push(3n**BigInt(m-1-t)*p);p<<=BigInt(c[i]);i=rho(i)}
  for(let mask=0;mask<3**m;mask++){
   stats.patterns++;let a=mask,E=Array(m),sum=0;for(let j=0;j<m;j++){E[j]=a%3-1;a=Math.floor(a/3);sum+=E[j]}if(sum!==1)continue;stats.net++;
   let N=coeff.reduce((v,z,t)=>v+z*BigInt(E[idx[t]]),0n);if(N%D)continue;stats.integer++;
   let G=Array(m);G[0]=N/D;i=0;let ok=true;for(let t=0;t<m;t++){if(G[i]<=0n||((G[i]%2n!==0n)!==(E[i]!==0))){ok=false;break}let n=3n*G[i]+BigInt(E[i]),q=1n<<BigInt(c[i]),j=rho(i);if(n%q){ok=false;break}let z=n/q;if(j===0)ck(z===G[0],"return");G[j]=z;i=j}
   if(!ok)continue;stats.positive++;let lo=G.reduce((a,b)=>a<b?a:b),hi=G.reduce((a,b)=>a>b?a:b);
   if(hi>2n*lo)continue;stats.narrow++;
   let e=[0],alt=E[m-1]===1;for(let j=0;j<m-1;j++){e.push(e[j]-E[j]);if(e[j+1]!==0&&e[j+1]!==1)alt=false}alt=alt&&e[m-1]===0;
   let physical=null;
   if(alt){stats.alternating++;const d=Array.from({length:m},(_,i)=>(k+rho(i)-i)/m);physical=e.map((z,j)=>d[j]+e[rho(j)]-z);ck(physical.some(v=>v<1),"mixed counterexample lost");}
   examples.push({m,k,G:G.map(String),E,alt,physical,lo:String(lo),hi:String(hi)});
  }
 }
 const J=32768n, B=2n**13107n;
 const scalars={
  exponent:2n*J>5n*13107n,
  gap_ratio:(640n-582n)*B>128n*194n,
  positive:B>194n,
  multiplicity: (780n-776n)*2n**(3n*J/5n)>10n,
  log3:3n**12n>2n**19n,
  rhin_count:3n*J>206n,
  sharper_count:7n*J>38n,
  rhin_core_count:1404n*J<2n**26n,
  sharper_core_count:468n*J<2n**24n,
  monotonicity:4n*J>15n
 };
 ck(Object.values(scalars).every(Boolean),"scalar");
 ck(ct.unscaledSeamFailures>0&&ct.wrongClockFailures>0&&ct.wrongSignFailures>0&&stats.narrow===6&&stats.alternating===1,"negative");
 return {ct,sample,stats,examples,scalars};
}
console.log(JSON.stringify(audit(),null,2));
