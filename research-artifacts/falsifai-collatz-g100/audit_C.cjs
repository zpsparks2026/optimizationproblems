function auditG100C(){
 const ok=(x,s)=>{if(!x)throw Error(s)},abs=x=>x<0n?-x:x,mod=(x,m)=>((x%m)+m)%m,gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 function inv(a,m){if(m===1n)return 0n;let r=m,s=mod(a,m),u=0n,v=1n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v]}ok(r===1n,"unit");return mod(u,m)}
 const next=(i,m,k)=>(i+m-k%m)%m,prev=(i,m,k)=>(i+k)%m,d=(i,m,k)=>(k+next(i,m,k)-i)/m;
 const D=v=>[2n*v.at(-1),...v.slice(0,-1)].map((x,i)=>x-v[i]);
 const maxabs=v=>v.reduce((a,x)=>abs(x)>a?abs(x):a,0n);
 function adv(q,i,t,m,k){let A=0n,S=0,j=i;for(let u=0;u<t;u++){A=3n*A+(1n<<BigInt(S))*q[j];S+=d(j,m,k);j=next(j,m,k)}return {i,j,t,S,A}}
 function lift(q,m,k){let R=2n**BigInt(k)-3n**BigInt(m);let u=q.map((_,i)=>{let a=adv(q,i,m,m,k);ok(a.j===i&&a.S===k,"return");return a.A});ok(u.every((x,i)=>(1n<<BigInt(d(i,m,k)))*u[next(i,m,k)]===3n*x+R*q[i]),"lift");return [u,R]}
 function partition(m,b){let n=Math.floor(m/b);ok(n>=1,"nonempty partition");return Array.from({length:n},(_,i)=>i===n-1?m-b*(n-1):b)}
 function triples(q,m,k,lens){let i=0;const v=lens.map(t=>{let a=adv(q,i,t,m,k);i=a.j;return a});ok(i===0&&lens.reduce((a,b)=>a+b,0)===m,"cyclic cover");return v}
 function residue(A,S,t){let M=1n<<BigInt(S);return {M,r:mod(-A*inv(3n**BigInt(t),M),M)}}
 function rep(r,M,H){let z=r<=H?r:r-M;return {z,yes:abs(z)<=H}}
 function past(q,i,L,m,k){let j=i,M=3n**BigInt(L),r=0n;for(let t=0;t<L;t++)j=prev(j,m,k);for(let t=0;t<L;t++){r=mod((3n*r+q[j])*inv(1n<<BigInt(d(j,m,k)),M),M);j=next(j,m,k)}ok(j===i,"past");return r}
 function check(q,u,R,m,k,H,F,b,c){
   let lens=partition(m,b),v=triples(q,m,k,lens),all=true,zs=[],Dlt=Math.max(...lens),L=0;
   ok(3n*(1n<<BigInt(b))>9n*H+4n*F*BigInt(b),"block guard");
   while(3n**BigInt(L+1)<=9n*H+2n*F*BigInt(Dlt))L++;
   const N=3n**BigInt(L);let mixedAll=true,mzs=[];
   for(let n=0;n<v.length;n++){
    let a=v[n],p=v[(n+1)%v.length],S=a.S+p.S,A=3n**BigInt(p.t)*a.A+(1n<<BigInt(a.S))*p.A;
    let z=adv(q,a.i,a.t+p.t,m,k);ok(z.A===A&&z.S===S&&z.j===p.j,"two-block composition");c.blockComposition++;
    let {M,r}=residue(A,S,a.t+p.t);ok(r===mod(u[a.i]*inv(R,M),M),"dyadic residue vs true rational");c.dyadicComparisons++;
    let x=rep(r,M,H);all=all&&x.yes;zs.push(x.z);
    let w=adv(q,a.i,Dlt,m,k),r2=residue(w.A,w.S,Dlt),r3=past(q,a.i,L,m,k),crt=r2.r+r2.M*mod((r3-r2.r)*inv(r2.M,N),N);
    ok(crt===mod(u[a.i]*inv(R,r2.M*N),r2.M*N),"mixed residue vs true rational");c.mixedComparisons++;
    let y=rep(crt,r2.M*N,H);mixedAll=mixedAll&&y.yes;mzs.push(y.z);
   }
   let integer=u.every(x=>x%R===0n);ok(all===integer&&mixedAll===integer,"sparse equivalence");
   if(all){for(let n=0;n<v.length;n++){let a=v[n],nx=(n+1)%v.length;ok(zs[n]===mzs[n]&&zs[n]*R===u[a.i],"same state");ok((1n<<BigInt(a.S))*zs[nx]===3n**BigInt(a.t)*zs[n]+a.A,"endpoint closure");let x=zs[n],j=a.i;for(let t=0;t<a.t;t++){let num=3n*x+q[j],den=1n<<BigInt(d(j,m,k));ok(num%den===0n,"prefix integer");x=num/den;j=next(j,m,k);ok(x*R===u[j],"full prefix match");c.integerPrefixEdges++}}c.integralPasses++}
   else c.nonintegralRejects++;
   c.partitions++;c.anchors+=v.length;if(v.length===1)c.singleBlockPartitions++;
 }
 let c={clocks:0,partitions:0,anchors:0,blockComposition:0,dyadicComparisons:0,mixedComparisons:0,integralPasses:0,nonintegralRejects:0,integerPrefixEdges:0,singleBlockPartitions:0,skippedSmall:0,oneBlockNegative:null,scalarGuards:0};
 let seed=0x8f31;function bit(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed>>>31)}
 function tryCheck(q,u,R,m,k){let H=(maxabs(u)+R-1n)/R,F=maxabs(q),b=1;while(3n*(1n<<BigInt(b))<=9n*H+4n*F*BigInt(b))b++;
  if(b>m){c.skippedSmall++;return}
  for(let a of [...new Set([b,Math.min(b+2,m),Math.min(2*b,m)])])check(q,u,R,m,k,H,F,a,c)
 }
 for(let m=7;m<=83;m++){
  let k=1,B=3n**BigInt(m);while((1n<<BigInt(k))<=B)k++;if(gcd(m,k)!==1||k>=2*m||2*k<=3*m)continue;c.clocks++;
  for(let trial=0;trial<4;trial++){
   let f=Array.from({length:m},(_,i)=>1n+(i>0&&i<k-m?bit():0n)),[u,R]=lift(f,m,k);
   for(let r=0;r<=trial+2;r++){if(r){f=D(f);u=D(u)}tryCheck(f,u,R,m,k)}
   let x=Array.from({length:m},(_,i)=>BigInt(((i*i+trial*3*i+trial)%23)-11)),q=x.map((y,i)=>(1n<<BigInt(d(i,m,k)))*x[next(i,m,k)]-3n*y);tryCheck(q,x,1n,m,k);
  }
 }
 outer:for(let m=12;m<=64;m++){
  let k=1,B=3n**BigInt(m);while((1n<<BigInt(k))<=B)k++;if(gcd(m,k)!==1||k>=2*m||2*k<=3*m)continue;
  for(let b=2;b<=Math.floor(m/2);b++){
   let lens=partition(m,b),q=Array(m).fill(0n),j=0;
   for(let t of lens){for(let i=0;i<t-1;i++)j=next(j,m,k);q[j]=1n<<BigInt(d(j,m,k));j=next(j,m,k)}
   let [u,R]=lift(q,m,k),H=(maxabs(u)+R-1n)/R,F=maxabs(q);
   if(3n*(1n<<BigInt(b))<=9n*H+4n*F*BigInt(b)||u.every(x=>x%R===0n))continue;
   let v=triples(q,m,k,lens),one=v.every(a=>{let x=residue(a.A,a.S,a.t);return rep(x.r,x.M,H).yes});
   let two=v.every((a,i)=>{let p=v[(i+1)%v.length],x=residue(3n**BigInt(p.t)*a.A+(1n<<BigInt(a.S))*p.A,a.S+p.S,a.t+p.t);return rep(x.r,x.M,H).yes});
   if(one&&!two){c.oneBlockNegative={m,k,b,lens,H:String(H),F:String(F),R:String(R),q:q.map(String),anchors:v.map(a=>a.i),trueNumerators:v.map(a=>String(u[a.i]))};break outer}
  }
 }
 ok(c.oneBlockNegative&&c.integralPasses>0&&c.nonintegralRejects>0&&c.singleBlockPartitions>0,"nonvacuous");
 for(let n=3n;n<=100n;n++){ok(24n*(1n<<n)>9n+8n*n,"explicit b sufficient");c.scalarGuards++}
 return c;
}
console.log(JSON.stringify(auditG100C(),null,2));
