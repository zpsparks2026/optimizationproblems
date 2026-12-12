"use strict";
function replay(){
 const abs=x=>x<0n?-x:x,mod=(x,m)=>(x%m+m)%m;
 const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){const t=a%b;a=b;b=t}return a};
 const ck=(p,msg)=>{if(!p)throw Error(msg)};
 const stats={clocks:0,admissible_second_companions:0,masks:0,second_recurrences:0,forcing_sum_checks:0,power_denominator_checks:0,joint_denominator_checks:0,direct_anchor_checks:0,negative_controls:0};
 ck(2n**158n<3n**100n&&3n**100n<2n**159n,"ratio bracket");
 for(let r=1n;r<=7n;r++){
  const lo=41n*r,hi=42n*r;
  for(let n=0n;n<=3n;n++)ck(hi<=100n*n-5n||lo>=100n*n+5n,"small t interval");
 }
 // Larger toy clocks repair the zero-coverage defect of the first audit.
 // Bounded selection: at most 25 admissible clocks, each with three masks.
 for(let M=800;M<=2000&&stats.admissible_second_companions<25;M+=7){
  let m=BigInt(M),R=1;while(BigInt(R+1)**8n<=m**3n)R++;
  let K=Math.floor(158*M/100);while(2n**BigInt(K)<=3n**m)K++;
  let k=BigInt(K);if(gcd(m,k)!==1n)continue;
  let s=2n*m-k,D=2n**k-3n**m;
  if(100n*s<=41n*m||100n*s>=42n*m)continue;
  stats.clocks++;
  let t1=0n,l1=m;
  for(let t=-R;t<=R;t++){if(t===0)continue;let l=mod(BigInt(t)*s,m);if(l>0n&&l<l1){l1=l;t1=BigInt(t)}}
  let b1=(k*t1+l1)/m,g=gcd(b1,t1);b1/=g;t1/=g;l1/=g;
  let r1=abs(t1);if(r1<8n)continue;
  let t2,b2,l2;
  const sign=t1<0n?-1n:1n;
  for(let t=-r1/2n;t<=r1/2n;t++){
   const numer=b1*t+sign;if(numer%t1!==0n)continue;
   t2=t;b2=numer/t1;l2=m*b2-k*t2;break;
  }
  ck(t2!==undefined&&b1*t2-b2*t1===-sign,"basis");
  if(l2<=0n||1000n*2n*l2>=306n*m)continue;
  stats.admissible_second_companions++;
  const pairs=[[t1,b1,l1],[t2,b2,l2]],C=pairs.map(([t,b])=>abs(2n**abs(b)-3n**abs(t)));
  ck(gcd(C[0],C[1])===1n,"multipliers");
  const rho=Array.from({length:M},(_,i)=>Number(mod(BigInt(i)+s,m))),d=rho.map((j,i)=>(k+BigInt(j-i))/m);
  const prev=Array(M);rho.forEach((j,i)=>prev[j]=i);
  const U=(v,L)=>v.map((_,j)=>{let i=mod(BigInt(j)-L,m);return (BigInt(j)<L?2n:1n)*v[Number(i)]});
  const diff=(v,L)=>U(v,L).map((x,j)=>x-v[j]);
  for(let pattern=0;pattern<3;pattern++){
   let e=Array.from({length:M},(_,i)=>i>0&&500*i<347*M&&pattern>0&&((i*17+pattern*31)%11<5)?1:0);
   let change=true;while(change){change=false;for(let i=0;i<M;i++)if(d[i]===1n&&e[i]&&!e[rho[i]]){e[i]=0;change=true}}
   const f=e.map(x=>BigInt(1+x));
   function direct(j){
    let cur=j,acc=0n,B=0n;
    for(let v=0;v<M;v++){acc=3n*acc+2n**B*f[cur];B+=d[cur];cur=rho[cur]}
    ck(cur===j&&B===k,"clock");return acc;
   }
   let Y=Array(M);Y[0]=direct(0);
   let cur=0;
   for(let h=0;h<M;h++){
    let i=prev[cur],num=2n**d[i]*Y[cur]-D*f[i];ck(num%3n===0n,"reverse exact");
    if(i===0)ck(num/3n===Y[0],"reverse closes");else Y[i]=num/3n;
    cur=i;
   }
   for(let i of [Math.floor(M/3),Math.floor(M/2),M-1]){ck(Y[i]===direct(i),"independent anchor");stats.direct_anchor_checks++}
   for(let i=0;i<M;i++)ck(2n**d[i]*Y[rho[i]]===3n*Y[i]+D*f[i],"Y recurrence");
   const delta=D/gcd(D,Y[0]);stats.masks++;
   const E=diff(diff(f,l2),l2),h=diff(diff(Y,l2),l2);
   ck(E.reduce((a,b)=>a+b,0n)===0n,"sum zero");stats.forcing_sum_checks++;
   for(let j=0;j<M;j++){
    ck(abs(E[j])<=2n,"forcing support");
    ck(2n**d[j]*h[rho[j]]===3n*h[j]+D*E[j],"second recurrence");
    stats.second_recurrences++;
   }
   let den=[];
   for(let a=0;a<2;a++){
    let v=Y.slice();den[a]=[];
    for(let q=1;q<=4;q++){
     v=diff(v,pairs[a][2]);
     const expected=delta/gcd(delta,C[a]**BigInt(q));
     let ds=v.map(x=>D/gcd(D,x));for(let z of ds){ck(z===expected,"power denominator");stats.power_denominator_checks++}
     den[a].push(ds);
    }
   }
   for(let q=0;q<4;q++)for(let p=0;p<4;p++)for(let j=0;j<M;j++){
    let a=den[0][q][j],b=den[1][p][j];ck(a*b/gcd(a,b)===delta,"joint denominators");stats.joint_denominator_checks++;
   }
  }
 }
 ck(stats.admissible_second_companions===25&&stats.second_recurrences>0,"nonvacuous coverage");
 let f=[1n,1n,1n,1n,1n,2n],U=v=>[2n*v[5],...v.slice(0,5)],diff=v=>U(v).map((x,i)=>x-v[i]);
 ck(diff(diff(f)).reduce((a,b)=>a+b,0n)===-1n,"wrap countercontrol");stats.negative_controls++;
 return stats;
}
console.log(JSON.stringify(replay(),null,2));
