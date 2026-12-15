function check(){
  const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a||1n};
  const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const d=gcd(a,b);return [a/d,b/d]};
  const add=(x,y)=>q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
  const mul=(x,y)=>q(x[0]*y[0],x[1]*y[1]);
  const neg=x=>[-x[0],x[1]], sub=(x,y)=>add(x,neg(y)),abs=x=>x[0]<0n?neg(x):x,le=(x,y)=>x[0]*y[1]<=y[0]*x[1];
  const eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
  const assert=(x,msg)=>{if(!x)throw Error(msg)};
  const fac=n=>{let f=1n;for(let i=1n;i<=n;i++)f*=i;return f};
  const sum=xs=>xs.reduce(add,q(0));
  let weights=0,moments=0,jet=0,cheb=0,negative=0,sector=0,sectorNegative=0,c030=0;
  for(let m=1;m<=32;m++){
    for(let K of [1,2,7,19]){
      let ks=Array.from({length:m+1},(_,i)=>BigInt(K)*(1n+8n*BigInt(i)**2n));
      let ws=ks.map((ki,i)=>ks.reduce((v,kj,j)=>j===i?v:mul(v,q(kj,kj-ki)),q(1)));
      let W=sum(ws.map(abs));
      assert(le(W,q(2))&&!eq(W,q(2)),"variation");weights++;
      let w0=ws[0];
      for(let i=1;i<=m;i++){
        let I=BigInt(i),M=BigInt(m);
        let expected=mul(w0,q((i%2?-2n:2n)*fac(M)**2n,(1n+8n*I**2n)*fac(M-I)*fac(M+I)));
        assert(eq(expected,ws[i]),"weight ratio");weights++;
      }
      for(let d=0;d<=m;d++){
        assert(eq(sum(ws.map((w,i)=>mul(w,q(ks[i]**BigInt(d))))),q(d===0?1:0)),"power moment");moments++;
        let coefficients=ks.map(k=>{let r=q(1);for(let j=0;j<d;j++)r=mul(r,q(-(k+BigInt(j)),BigInt(j+1)));return r});
        assert(eq(sum(ws.map((w,i)=>mul(w,coefficients[i]))),q(d===0?1:0)),"rising factorial jet");jet++;
      }
      let L=ks[m],k=ks[0],x=q(-(L+k),L-k);
      let a=q(1),b=x;
      for(let j=2;j<=m;j++){let c=sub(mul(mul(q(2),x),b),a);a=b;b=c;}
      assert(le(abs(b),W),"Chebyshev lower bound");cheb++;
      assert(!eq(sum(ws.slice(0,-1)),q(1)),"drop last nonzero weight");negative++;
      let bad=ks.slice();bad[m]+=1n;
      assert(!eq(sum(ws.map((w,i)=>mul(w,q(bad[i])))),q(0)),"changed length");negative++;
    }
  }
  // For t=(a+ib)/d and lambda=(c+ie)/d, both in |arg|<=pi/4.
  for(let a=0;a<=10;a++)for(let b=-a;b<=a;b++)for(let c=0;c<=10;c++)for(let e=-c;e<=c;e++){
    let A=BigInt(a),B=BigInt(b),C=BigInt(c),E=BigInt(e),D=100n;
    let re=A*C-B*E, im=A*E+B*C;
    assert(re>=0n,"sector sign");
    assert((D+re)**2n+im**2n>=(D+re)**2n&&D+re>=D,"denominator expansion");sector++;
  }
  // Out-of-sector counterexample t=lambda=(1+2i)/10.
  assert((100n-3n)**2n+4n**2n<100n**2n,"sector hypothesis needed");sectorNegative++;
  // Exact C030 finite scalar controls (not independent operator proof).
  for(let n=3;n<=500;n++){
    let den=4*n;
    for(let i=2;i<=n;i++){
      let a=2*n+i,c=den-a;
      let v=a*a+c*c+(i<n?a*(c-1):0)+(i>2?(a-1)*c:0);
      assert(v<=den*(den-1),"C030 row");
      if(i>2&&i<n)assert(v===den*(den-1),"C030 interior");
      c030++;
    }
    assert(49152*n*n+258*n<=50000*n*n,"C030 product");c030++;
  }
  return {weights,moments,jet,cheb,negative,sector,sectorNegative,c030};
}
console.log(JSON.stringify(check(),null,2));
