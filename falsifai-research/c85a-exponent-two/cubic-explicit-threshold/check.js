function check(){
 const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
 class Q{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);this.a=a/g;this.b=b/g} add(x){return new Q(this.a*x.b+x.a*this.b,this.b*x.b)} sub(x){return new Q(this.a*x.b-x.a*this.b,this.b*x.b)} mul(x){return new Q(this.a*x.a,this.b*x.b)} div(x){return new Q(this.a*x.b,this.b*x.a)} lt(x){return this.a*x.b<x.a*this.b} pow(k){return new Q(this.a**BigInt(k),this.b**BigInt(k))} str(){return `${this.a}/${this.b}`}}
 const q=(a,b)=>new Q(a,b), one=q(1), L=q(250000), beta=q(2117,2000), alpha=q(1,12500), K=q(352,25), M=q(197,25), s=q(23,8), rad=q(3044,1000), A=K.mul(s).mul(rad), B=one.add(M.mul(s.pow(2)).div(s.sub(one))), C=M.div(K.mul(s.sub(one))), gamma=one.add(alpha).div(beta).add(q(2).div(L));
 let checks=0;const yes=(x,name)=>{if(!x)throw Error(name);checks++};
 yes(one.add(s.pow(2)).lt(rad.pow(2)),"radical");
 yes(q(65,24).add(q(1,100)).lt(q(11,4)),"exp upper");
 yes(q(11,4).pow(2).lt(q(8)),"exp squared");
 yes(q(8,3).lt(q(65,24)),"exp lower");
 yes(q(500).mul(L).lt(q(8,3).pow(20)),"base exponential");
 yes(q(21).mul(q(8)).mul(s).add(q(2).mul(M).mul(s).div(s.sub(one)).div(q(2).pow(20))).lt(q(500)),"residual factor");
 yes(q(100000).lt(one.add(alpha).mul(L).div(beta)),"large n");
 yes(gamma.lt(one),"size <= L");
 yes(B.add(A.mul(C)).lt(q(73)),"linear coefficient");
 yes(A.mul(C).add(B.mul(C)).mul(one.add(q(1,100000))).lt(q(50)),"mixed constant");
 const upper=A.mul(gamma.pow(2)).add(q(73).mul(gamma).div(L)).add(q(50).div(L.pow(2)));
 yes(upper.lt(q(54999,500)),"uniform 109.998");
 yes(q(54999,500).lt(q(110)),"strict 110");
 yes(q(1,12500).mul(L).str()==="20/1","exponent base");
 // Exact independent reconstruction of the mixed product expansion over representative sizes.
 let rows=0;for(let n=100000;n<=100256;n++){const m=q(n+1),actual=one.add(C.div(q(n))).mul(A.mul(m.pow(2)).add(B.mul(m))),envelope=A.mul(m.pow(2)).add(q(73).mul(m)).add(q(50));if(!actual.lt(envelope))throw Error("mixed row");rows++}
 // Reject a tighter endpoint not certified by this envelope and an inadequate exponent base.
 let negatives=0; if(!upper.lt(q(109997,1000)))negatives++;else throw Error("negative tighter endpoint");
 if(!q(500).mul(L).lt(q(2).pow(20)))negatives++;else throw Error("negative weak exponential lower");
 return {exact_scalar_checks:checks,mixed_product_rows:rows,negative_controls_rejected:negatives,A:A.str(),B:B.str(),C:C.str(),gamma:gamma.str(),upper:upper.str(),slack:q(54999,500).sub(upper).str()};
}
console.log(JSON.stringify(check(),null,2));
