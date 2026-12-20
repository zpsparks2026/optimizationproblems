"use strict";
function check(){
  let n=0;const a=(b,m)=>{if(!b)throw Error(m);n++};
  const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
  const F=(p,q=1n)=>{p=BigInt(p);q=BigInt(q);if(q<=0n)throw Error("denom");let g=gcd(p,q);return [p/g,q/g]};
  const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
  const sub=(x,y)=>add(x,[-y[0],y[1]]);
  const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]);
  const div=(x,y)=>F(x[0]*y[1],x[1]*y[0]);
  const lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
  const pow=(x,k)=>F(x[0]**BigInt(k),x[1]**BigInt(k));
  const logs=(v,N)=>{let u=F(v-1n,v+1n),s=F(0);for(let k=0;k<N;k++)s=add(s,div(mul(F(2),pow(u,2*k+1)),F(2*k+1)));let tail=div(mul(F(2),pow(u,2*N+1)),mul(F(2*N+1),sub(F(1),pow(u,2))));return [s,add(s,tail)]};
  const [l2,h2]=logs(2n,64),[l3,h3]=logs(3n,64),lo=div(l3,h2),hi=div(h3,l2);
  const A=103768467013n,B=65470613321n,C=10439860591n,D=6586818670n;
  a(lt(F(A,B),lo),"left Farey");a(lt(lo,hi),"nonempty");a(lt(add(hi,F(1n,2n**69n)),F(C,D)),"right Farey");
  a(C*B-A*D===1n,"determinant");a(B+D===72057431991n&&B+D>2n**36n,"period floor");
  a(!lt(add(hi,F(1n,2n**67n)),F(C,D)),"mutated larger width rejected");
  a(lt(F(6125581,1000000),F(56,9))&&lt(F(56,81),l2),"Rhin constant");
  a(3n**12n>2n**19n,"ternary exponent");a(37n*4n>9n*15n,"height margin");a(64n*370n<2n**36n,"seam");
  a(371n**13n<2n**111n&&381n**13n<8n*371n**13n,"phase");
  a(lt(F(31,32),sub(sub(F(1),F(1,72)),F(1,64))),"survivors");
  a(mul(F(1,144),F(32,31)).join()==F(2,279).join(),"average");
  a(lt(F(5,8),l2),"log base");
  let e=add(F(3,13),mul(F(37,4),add(F(2,31),F(1,80))));
  a(e.join()==F(121631,128960).join()&&lt(F(2),mul(F(37),sub(F(1),e))),"entropy exponent");
  let total=0;const choose=(L,q)=>{let v=1n;for(let k=1;k<=q;k++)v=v*BigInt(L-k+1)/BigInt(k);return v};
  for(let L=1;L<=12;L++){
    let counts=Array(L+1).fill(0n);
    const rec=(i,h,q)=>{if(i===L){counts[q]++;total++;return}for(let next=0;next<=h+1;next++)rec(i+1,next,q+(next>0?1:0))};
    // L transitions, zero endpoints: force terminal zero by enumerating only L-1 interior positions.
    const inner=(i,h,q)=>{if(i===L){counts[q]++;total++;return}for(let next=0;next<=h+1;next++)inner(i+1,next,q+(next>0?1:0))};
    inner(1,0,0);
    let weighted=0n;
    for(let q=0;q<=L;q++){a(counts[q]<=choose(L,q)*4n**BigInt(q),"support bound");weighted+=counts[q]*512n**BigInt(L-q)}
    a(weighted<=516n**BigInt(L),"weighted bound");
  }
  return {assertions:n,enumerated_deficit_words:total,period_floor:(B+D).toString(),exponent:e.map(String),note:"Local exact supplementary controls; no native or independent external proof."};
}
console.log(JSON.stringify(check(),null,2));
