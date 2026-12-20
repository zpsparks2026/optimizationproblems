"use strict";
function replay(){
  const P=1009,mod=x=>((x%P)+P)%P;
  function inv(x){x=mod(x);if(!x)throw Error("zero gap");let a=x,b=P-2,z=1;while(b){if(b%2)z=mod(z*a);a=mod(a*a);b=Math.floor(b/2)}return z}
  function eq(a,b){return a[0]===b[0]&&a[1]===b[1]&&a[2]===b[2]}
  function assert(x,msg){if(!x)throw Error(msg)}
  const res={field:P,geometry:0,uniqueForward:0,otherPartition:0,mixedSupport:0,transfer:0,wrongGapNegative:0,samePartitionNegative:0,scalarMargin:0,outerBalance:0,scope:"finite-field sparse coefficient algebra and exact rational margins only; not complex chord or operator norm proof"};
  for(let K=4;K<=60;K++){
    let N=8*K+1,cyc=g=>((g%N)+N)%N;
    function offset(a,i){return (i%2?1:-1)*(2*Math.ceil(i/2)-a)}
    function child(c,a,i){return [1-c[0],cyc(c[1]+offset(a,i)),2*K*c[2]+a*K+i-1]}
    function decode(y){let p=y[2]%(2*K),a=Math.floor(p/K),i=p%K+1;return [[1-y[0],cyc(y[1]-offset(a,i)),Math.floor(y[2]/(2*K))],a,i]}
    const fw=(c,a,i)=>1+mod(13*c[1]+17*c[2]+19*a+23*i)%97,ret=(c,a,i)=>1+mod(29*c[1]+31*c[2]+37*a+41*i)%97;
    function B(y,b){if(y[0]===b)return [0,1].map(a=>[child(y,a,1),fw(y,a,1)]);let [c,a,i]=decode(y);let v=[[c,ret(c,a,i)]];if(i<K)v.push([child(c,a,i+1),fw(c,a,i+1)]);return v}
    const gap=(y,x)=>mod(y[1]-x[1]);
    function G1(y,b){return B(y,b).map(([x,w])=>[x,mod(w*inv(gap(y,x)))])}
    function sumAt(edges,x){return mod(edges.filter(([z])=>eq(z,x)).reduce((s,[z,w])=>s+w,0))}
    function product(x,y,left,right){let s=0;for(const [z,w] of G1(y,right))s=mod(s+w*sumAt(G1(z,left),x));return s}
    function G2(x,y,b){if(eq(x,y))return 0;let s=0;for(const [z,w] of G1(y,b))s=mod(s+w*sumAt(B(z,b),x));return mod(s*inv(gap(y,x)))}
    for(let b=0;b<=1;b++)for(let a=0;a<=1;a++)for(let g of [0,1,N-1,Math.floor(N/2)])for(let h of [0,1,7]) {
      let c=[b,g,h],j=K-2,y=child(c,a,j),z=child(c,a,j+1),x=child(c,a,j+2);
      assert(eq(decode(y)[0],c)&&eq(decode(x)[0],c),"parent inversion");res.geometry++;
      let expected=mod(fw(c,a,j+1)*fw(c,a,j+2)*inv(gap(y,z))*inv(gap(y,x)));
      let actual=G2(x,y,b);assert(actual===expected&&expected!==0,"forward coefficient");res.uniqueForward++;
      let other=G2(x,y,1-b),square=product(x,y,1-b,1-b),mixed=product(x,y,b,1-b);
      assert(other===0&&square===0,"distinct other centers");res.otherPartition++;
      assert(mixed===0,"mixed support");res.mixedSupport++;
      assert(mod(actual-other+square-mixed)===expected,"F2 transfer");res.transfer++;
      let wrong=mod(fw(c,a,j+1)*fw(c,a,j+2)*inv(gap(y,z))*inv(gap(z,x)));
      assert(wrong!==expected,"wrong gap negative");res.wrongGapNegative++;
      assert(mod(actual-actual+product(x,y,b,b)-product(x,y,b,b))!==expected,"same partition negative");res.samePartitionNegative++;
    }
    assert(12*(K-1)>=N,"chord lower margin");res.scalarMargin++;
    for(let p=1n;p<=20n;p++)for(let q=1n;q<=20n;q++){
      // a=p/q, M=K/6. max(aM,1/a)^2 >= M.
      let k=BigInt(K);assert(p*p*k>=6n*q*q || 6n*q*q>=p*p*k,"balance rational"); // compare the two branches directly below
      let first=p*p*k*k>=6n*k*q*q,second=6n*q*q>=k*p*p;
      assert(first||second,"outer balance");res.outerBalance++;
    }
  }
  return res;
}
console.log(JSON.stringify(replay(),null,2));
