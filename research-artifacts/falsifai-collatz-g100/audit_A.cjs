function auditG100A(){
 const ok=(x,s)=>{if(!x)throw Error(s)};
 const abs=x=>x<0n?-x:x,mod=(x,m)=>((x%m)+m)%m;
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 function inv(a,m){if(m===1n)return 0n;let r=m,s=mod(a,m),u=0n,v=1n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v]}ok(r===1n,"unit");return mod(u,m)}
 const next=(i,m,k)=>(i+m-k%m)%m,prev=(i,m,k)=>(i+k)%m,d=(i,m,k)=>(k+next(i,m,k)-i)/m;
 const T=v=>[2n*v.at(-1),...v.slice(0,-1)],D=v=>T(v).map((x,i)=>x-v[i]);
 const maxabs=v=>v.reduce((a,x)=>abs(x)>a?abs(x):a,0n);
 function lift(f,m,k){const R=2n**BigInt(k)-3n**BigInt(m);ok(R>0n,"positive");const u=f.map((_,i)=>{let A=0n,S=0,j=i;for(let t=0;t<m;t++){A=3n*A+(1n<<BigInt(S))*f[j];S+=d(j,m,k);j=next(j,m,k)}ok(S===k&&j===i,"primitive return");return A});ok(u.every((x,i)=>(1n<<BigInt(d(i,m,k)))*u[next(i,m,k)]===3n*x+R*f[i]),"physical lift");return [u,R]}
 function adv(q,i,K,m,k){let A=0n,S=0;for(let t=0;t<K;t++){A=3n*A+(1n<<BigInt(S))*q[i];S+=d(i,m,k);i=next(i,m,k)}return {A,S,j:i}}
 function past(q,i,L,m,k){let j=i,M=3n**BigInt(L),r=0n;for(let t=0;t<L;t++)j=prev(j,m,k);for(let t=0;t<L;t++){r=mod((3n*r+q[j])*inv(1n<<BigInt(d(j,m,k)),M),M);j=next(j,m,k)}ok(j===i,"past window");return r}
 function check(q,u,R,m,k,H,L,K,c,strict=true){
  const N=3n**BigInt(L),F=maxabs(q);let i=0,r=past(q,i,L,m,k),{A,S,j}=adv(q,i,K,m,k),all=true,states=Array(m);
  for(let t=0;t<m;t++){
   let P=1n<<BigInt(S),M=P*N,rp=mod(-A*inv(3n**BigInt(K),P),P),z=rp+P*mod((r-rp)*inv(P,N),N);
   ok(!strict||M>7n*H+F,"modulus sufficient");
   ok(z===mod(u[i]*inv(R,M),M),"independent rational residue");c.residueComparisons++;
   let direct=adv(q,i,K,m,k);ok(A===direct.A&&S===direct.S&&j===direct.j&&r===past(q,i,L,m,k),"rolling vs direct");c.rollingComparisons++;
   if(z>H)z-=M;let yes=abs(z)<=H;all=all&&yes;states[i]=z;
   let a=1n<<BigInt(d(i,m,k));r=mod((3n*r+q[i])*inv(a,N),N);
   if(K>0){let num=3n*A-3n**BigInt(K)*q[i]+(1n<<BigInt(S))*q[j];ok(num%a===0n,"exact slide");A=num/a;S+=d(j,m,k)-d(i,m,k);j=next(j,m,k)}
   else j=next(j,m,k);
   i=next(i,m,k)
  }
  const integral=u.every(x=>x%R===0n);
  if(strict){ok(all===integral,"all-site equivalence");if(all){ok(states.every((x,i)=>(1n<<BigInt(d(i,m,k)))*states[next(i,m,k)]===3n*x+q[i]),"global recurrence");c.integralPasses++}else c.nonintegralRejects++;c.completeTests++}
  return {all,integral,states};
 }
 function windows(H,F,mode){let L=0,K=0,M=1n;while(M<=7n*H+F){if(mode===0||(mode===2&&L<=K)){L++;M*=3n}else{K++;M*=2n}}return [L,K]}
 let c={clockControls:0,maskControls:0,filterRecurrences:0,forcingBounds:0,heightBounds:0,linearCapChecks:0,unimodularChecks:0,residueComparisons:0,rollingComparisons:0,completeTests:0,integralPasses:0,nonintegralRejects:0,syntheticSigned:0,insufficientModulus:null};
 let seed=0x8c41d;function bit(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed>>>31)}
 for(let m=2;m<=37;m++){
  let k=1,B=3n**BigInt(m);while((1n<<BigInt(k))<=B)k++;
  if(gcd(m,k)!==1||k>=2*m||2*k<=3*m)continue;
  const A=1n<<BigInt(k),R=A-B;ok(A<2n*B,"Lambda<1");c.clockControls++;
  for(let r=1;r<=Math.min(15,m-1);r++){
   let b=Math.min(k-m,m-r),num=m<=8?2**Math.max(0,b-1):4;
   for(let trial=0;trial<num;trial++){
    let f=Array.from({length:m},(_,i)=>1n+(i>0&&i<b?(m<=8?BigInt((trial>>(i-1))&1):trial===0?0n:trial===1?1n:bit()):0n));
    let [u,den]=lift(f,m,k);ok(den===R,"return");c.maskControls++;
    let g=u,q=f;for(let j=0;j<r;j++){g=D(g);q=D(q)}
    let F=1n<<BigInt(r-1);ok(maxabs(q)<=F,"sharp binary tail bound");c.forcingBounds++;
    let M=BigInt(m)**BigInt(r-1);
    for(let i=0;i<m;i++){
      ok((1n<<BigInt(d(i,m,k)))*g[next(i,m,k)]===3n*g[i]+R*q[i],"filtered recurrence");c.filterRecurrences++;
      ok(3n*abs(g[i])*M<8n*A+2n*F*BigInt(m-1)*R*M,"height from Lambda>=R/A");c.heightBounds++;
    }
    if(r===15&&R*BigInt(2*m)**14n>A){ok(maxabs(g)<R*(1n<<14n)*BigInt(m),"linear cap");c.linearCapChecks++}
    // Direct one-step integer inverse; compose the same identity r times.
    let v=D(g),s=Array(m).fill(0n);for(let j=0;j<m;j++){s=s.map((x,i)=>x+v[i]);v=T(v)}ok(s.every((x,i)=>x===g[i]),"D inverse");c.unimodularChecks++;
    ok(g.every(x=>x%R===0n)===u.every(x=>x%R===0n),"D^r integrality");
    let H=(maxabs(g)+R-1n)/R;
    for(let mode=0;mode<3;mode++){let [L,K]=windows(H,F,mode);check(q,g,R,m,k,H,L,K,c)}
   }
  }
  for(let trial=0;trial<5;trial++){
   let u=Array.from({length:m},(_,i)=>BigInt(((i*i+trial*7*i+trial*trial)%31)-15)),q=u.map((x,i)=>(1n<<BigInt(d(i,m,k)))*u[next(i,m,k)]-3n*x),H=maxabs(u),F=maxabs(q);
   for(let mode=0;mode<3;mode++){let [L,K]=windows(H,F,mode);check(q,u,1n,m,k,H,L,K,c)}
   c.syntheticSigned++;
  }
 }
 outer:for(let m=3;m<=9;m++){
  let k=1,B=3n**BigInt(m);while((1n<<BigInt(k))<=B)k++;
  if(gcd(m,k)!==1||k>=2*m||2*k<=3*m)continue;
  for(let t=0;t<5**Math.min(m,5);t++){
   let q=Array.from({length:m},(_,i)=>BigInt(Math.floor(t/5**i)%5-2));
   let [u,R]=lift(q,m,k);if(u.every(x=>x%R===0n))continue;
   let H=(maxabs(u)+R-1n)/R,F=maxabs(q);
   for(let L=0;L<=6;L++){let M=3n**BigInt(L);if(M<=2n*H||M>7n*H+F)continue;let s=check(q,u,R,m,k,H,L,0,c,false);if(s.all){c.insufficientModulus={m,k,L,H:String(H),F:String(F),M:String(M),R:String(R),q:q.map(String),u:u.map(String),representatives:s.states.map(String)};break outer}}
  }
 }
 ok(c.insufficientModulus!==null,"nonvacuous insufficient modulus");
 return c;
}
console.log(JSON.stringify(auditG100A(),null,2));
