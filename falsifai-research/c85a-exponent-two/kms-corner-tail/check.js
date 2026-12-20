function check(){
  const abs=x=>x<0n?-x:x, gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
  const Q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
  const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]), inv=a=>Q(a[1],a[0]), div=(a,b)=>mul(a,inv(b)), sub=(a,b)=>add(a,Q(-b[0],b[1])), cmp=(a,b)=>a[0]*b[1]-b[0]*a[1], min=(a,b)=>cmp(a,b)<=0n?a:b;
  const pow=(a,k)=>k<0?pow(inv(a),-k):Q(a[0]**BigInt(k),a[1]**BigInt(k));
  const one=Q(1),zero=Q(0);let weights=0,cyclic=0,negativeSign=0,corner=0,finite=0;
  const ok=(v,s)=>{if(!v)throw Error(s)};
  for(const t of [Q(1,2),Q(2,3),Q(3,4),Q(9,10)]){
    for(let n=3;n<=36;n++){
      const w=div(mul(sub(one,t),pow(t,n-1)),sub(one,pow(t,n)));
      let sum=zero;
      for(let m=0;m<=2*n;m++){
        sum=add(sum,min(one,mul(w,pow(t,-m))));
        const lam=div(sum,Q(m+1)), upper=min(one,pow(t,n-1-m)), lower=div(mul(sub(one,t),upper),Q(m+1));
        ok(cmp(lower,lam)<=0n&&cmp(lam,upper)<=0n,"weight envelope");
        ok(cmp(lam,one)<0n,"strict improvement");weights+=2;
      }
      // Two matrix units p=(1,0), q=(n,n-1) have grade -1; r=(2,0) grade -2.
      // X=|r><p|, E=|p><q|, D=|q><r|. XED=P_r, EDX=P_p.
      // Normalizing constants cancel. Verify both cyclic and corner weight formula.
      const outerSum=Array.from({length:n},(_,i)=>pow(t,-i-1)).reduce(add,zero);
      const innerSum=Array.from({length:n},(_,i)=>pow(t,i)).reduce(add,zero);
      const p=div(pow(t,-1),mul(outerSum,innerSum)), rr=div(pow(t,-2),mul(outerSum,innerSum));
      ok(cmp(rr,mul(pow(t,-1),p))===0n,"KMS cyclic sign");cyclic++;
      ok(cmp(p,div(w,innerSum))===0n&&cmp(p,w)<=0n,"corner trace weight");corner++;
      ok(cmp(rr,mul(t,p))!==0n,"reversed modular factor negative");negativeSign++;
    }
    // All pairs of inverse matrix units in a finite product grade model.
    for(let n=2;n<=9;n++)for(let i=1;i<=n;i++)for(let a=0;a<n;a++)for(let j=1;j<=n;j++)for(let b=0;b<n;b++){
      const d=a-i-(b-j), A=pow(t,a-i), B=pow(t,b-j);
      ok(cmp(A,mul(pow(t,d),B))===0n,"monomial KMS");cyclic++;
      if(d){ok(cmp(A,mul(pow(t,-d),B))!==0n,"wrong sign");negativeSign++}
    }
  }
  const tu=Q(618034,1000000);ok(cmp(sub(add(mul(tu,tu),tu),one),zero)>0n,"golden ratio upper");finite++;
  function fact(m){let f=1n;for(let i=2;i<=m;i++)f*=BigInt(i);return f}
  const examples=[];
  for(let n of [128,256,512,1024,2048]){
    const x=Q(71*n,100), e=Q(65*n,2n**BigInt(n-1)), m=Math.floor(71*n/100);
    ok(cmp(div(x,tu),Q(n-1))>=0n&&cmp(x,Q(n+1))<0n&&m>=Math.floor(n/2),"monotone first segment and tail ratios");finite++;
    const v=div(pow(x,n-1),Q(fact(n-1))), next=div(pow(x,n),Q(fact(n)));
    const U=add(mul(Q(n),v),div(next,sub(one,div(x,Q(n+1)))));
    const oldLower=div(pow(x,m),Q(fact(m)));
    let excluded=cmp(mul(e,U),one)<0n, oldPass=cmp(mul(e,oldLower),one)>=0n;
    if(n>=1024)ok(excluded&&oldPass,"strict finite separation");
    examples.push({n,x:`${x[0]}/${x[1]}`,excludedByNewUpper:excluded,oldTailAtLeastOne:oldPass});finite++;
  }
  return {weights,cyclic,corner,negativeSign,finite,examples};
}
console.log(JSON.stringify(check(),null,2));
