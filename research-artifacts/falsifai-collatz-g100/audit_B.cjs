function auditG100B(){
 const ok=(x,s)=>{if(!x)throw Error(s)},abs=x=>x<0n?-x:x;
 const mod=(x,m)=>((x%m)+m)%m, gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 function inv(a,m){let r=m,s=((a%m)+m)%m,u=0,v=1;while(s){let q=Math.floor(r/s);[r,s]=[s,r-q*s];[u,v]=[v,u-q*v]}ok(r===1,"Bezout unit");return ((u%m)+m)%m}
 const next=(i,m,k)=>(i+m-k%m)%m,d=(i,m,k)=>(k+next(i,m,k)-i)/m;
 function T(v,h){let m=v.length,a=Math.floor(h/m),b=h%m;return v.map((_,i)=>v[(i+m-b)%m]*(1n<<BigInt(a+(i<b?1:0))))}
 const D=(v,h)=>T(v,h).map((x,i)=>x-v[i]);
 const maxabs=v=>v.reduce((a,x)=>abs(x)>a?abs(x):a,0n);
 function power(v,h,r){for(let j=0;j<r;j++)v=D(v,h);return v}
 function lift(f,m,k){const R=2n**BigInt(k)-3n**BigInt(m);const u=f.map((_,i)=>{let A=0n,S=0,j=i;for(let t=0;t<m;t++){A=3n*A+(1n<<BigInt(S))*f[j];S+=d(j,m,k);j=next(j,m,k)}ok(S===k&&j===i,"primitive return");return A});ok(u.every((x,i)=>(1n<<BigInt(d(i,m,k)))*u[next(i,m,k)]===3n*x+R*f[i]),"physical lift");return [u,R]}
 function basis(m,k,N){let sites=Array.from({length:N+1},(_,t)=>({t,h:(((-k*t)%m)+m)%m})).sort((a,b)=>a.h-b.h);
  let best=null;for(let j=0;j<sites.length;j++){let a=sites[j],b=sites[(j+1)%sites.length],h=b.h-a.h+(j===sites.length-1?m:0),t=b.t-a.t;if(!best||h<best.h)best={h,t}}
  let {h,t}=best,b=(k*t+h)/m;ok(Number.isInteger(b)&&h*(N+1)<=m&&t!==0&&Math.abs(t)<=N,"circular gap");let g=gcd(b,t);h/=g;t/=g;b/=g;ok(gcd(b,t)===1&&h===m*b-k*t&&h>0&&h*Math.abs(t)<m,"primitive");
  let R=Math.abs(t);if(R<2)return null;
  let eps=Math.sign(t),t2=((-eps*inv(b,R))%R+R)%R;if(2*t2>R)t2-=R;
  let b2=(b*t2+eps)/t,h2=m*b2-k*t2;
  ok(Number.isInteger(b2)&&b*t2-b2*t===-eps&&t2!==0&&2*Math.abs(t2)<=R&&h2>0&&h2<m,"basis completion");
  ok(R*t*h2===m*t+R*h*t2&&gcd(h,h2)===1,"basis width and coprime shifts");
  return [{h,t,b},{h:h2,t:t2,b:b2}];
 }
 let c={clockControls:0,primitiveBases:0,skippedUnitTime:0,maskControls:0,filterIdentities:0,returnErrorBounds:0,filteredHeightBounds:0,forcingBounds:0,filteredRecurrences:0,jointIntegrality:0,multipleWrapFilters:0,syntheticRationalControls:0,scalarGuards:0,singleFilterNegative:null};
 let seed=0x41a2;function bit(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed>>>31)}
 for(let m=5;m<=95;m+=2){
  let k=1,B=3n**BigInt(m);while((1n<<BigInt(k))<=B)k++;if(gcd(m,k)!==1||k>=2*m||2*k<=3*m)continue;
  let A=1n<<BigInt(k);ok(A<2n*B,"Lambda<1");c.clockControls++;
  for(let N of [...new Set([2,3,Math.floor(Math.sqrt(m)),Math.floor(m/3)])]){if(N<1||N>=m)continue;let pairs=basis(m,k,N);if(!pairs){c.skippedUnitTime++;continue}c.primitiveBases++;
   for(let trial=0;trial<3;trial++){
    let f=Array.from({length:m},(_,i)=>1n+(i>0&&i<k-m?(trial===0?0n:trial===1?1n:bit()):0n)),[u,R]=lift(f,m,k),gs=[];c.maskControls++;
    for(let z=0;z<2;z++){
      let {h,t,b}=pairs[z],r=3+z+trial,rr=BigInt(r);
      ok(Math.sign(b)===Math.sign(t)&&Math.abs(b)<=2*Math.abs(t),"return exponent sign");
      let cn=t>0?2n**BigInt(b):3n**BigInt(-t),cd=t>0?3n**BigInt(t):2n**BigInt(-b),sn=cn-cd;
      let g=power(u,h,r),q=power(f,h,r);gs.push(g);
      if(r*h>=m)c.multipleWrapFilters++;
      let bv=D(u,h).map((v,i)=>cd*v-sn*u[i]);ok(maxabs(bv)<8n*BigInt(Math.abs(t))*cd*R,"exact return error");c.returnErrorBounds+=m;
      let rhs=u.map(v=>sn**rr*v),w=bv;
      for(let j=0;j<r;j++){let fac=sn**BigInt(r-1-j)*cd**BigInt(j);rhs=rhs.map((v,i)=>v+fac*w[i]);w=D(w,h)}
      ok(rhs.every((v,i)=>v===cd**rr*g[i]),"exact operator identity");c.filterIdentities+=m;
      for(let i=0;i<m;i++){ok((1n<<BigInt(d(i,m,k)))*g[next(i,m,k)]===3n*g[i]+R*q[i],"filtered recurrence");c.filteredRecurrences++}
      ok(maxabs(q)*BigInt(m)**rr<4n*BigInt(2*m+h)**rr,"weighted forcing bound");c.forcingBounds++;
      if(abs(sn)<cd){ok(3n*maxabs(g)*cd**rr<4n*BigInt(m)*A*abs(sn)**rr+24n*R*BigInt(Math.abs(t))*3n**rr*cd**rr,"exact height bound");c.filteredHeightBounds++}
    }
    ok(gs.every(g=>g.every(v=>v%R===0n))===u.every(v=>v%R===0n),"joint powers");c.jointIntegrality++;
   }
   for(let delta of [2n,3n,5n,7n,15n,31n]){let u=Array.from({length:m},(_,i)=>BigInt((i*i+N*i+2)%17)-8n);let x=power(u,pairs[0].h,3),y=power(u,pairs[1].h,5);ok((x.every(v=>v%delta===0n)&&y.every(v=>v%delta===0n))===u.every(v=>v%delta===0n),"arbitrary rational joint powers");c.syntheticRationalControls++}
  }
 }
 // A single nonunit filter can hide a denominator even if T-I is unimodular.
 let m=5,h=3,den=7n,u=Array(m).fill(0n),i=0;u[0]=1n;for(let t=0;t<m-1;t++){let j=(i+h)%m;u[j]=mod(u[i]*(i+h>=m?2n:1n),den);i=j}
 ok(u.some(x=>x%den!==0n)&&power(u,3,4).every(x=>x%den===0n)&&power(u,2,5).some(x=>x%den!==0n),"single filter negative");c.singleFilterNegative={m,den:String(den),numerators:u.map(String),h1:3,h2:2};
 let J=1n<<31n,Q=1n<<24n,j=32768n;
 for(let v of [
  3n**5n<2n**8n,
  (15n*(J+1n)+23n)*(Q+1n)*1000n<653n*J*23n*Q,
  15n*(Q+1n)*1000n<653n*23n*Q,
  7n*J>772n*800n,
  J>976n*25n,
  23n*J>4n*4000n,
  69n*J>16n*100n,
  37n*J>2n*1000n,
  J>4n*50n,
  j>224n,
  j>4n*3375n,
  j>20n*1350n,
  3n**840n<2n**1344n
 ]){ok(v,"scalar guard");c.scalarGuards++}
 ok(c.primitiveBases>0&&c.multipleWrapFilters>0&&c.filteredHeightBounds>0,"nonvacuous");
 return c;
}
console.log(JSON.stringify(auditG100B(),null,2));
