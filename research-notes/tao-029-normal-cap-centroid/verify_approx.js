function gcd(a,b){while(b){[a,b]=[b,a%b]}return a<0n?-a:a}
class F{constructor(a,b=1n){a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);this.a=a/g;this.b=b/g}
 add(o){return new F(this.a*o.b+o.a*this.b,this.b*o.b)}
 sub(o){return new F(this.a*o.b-o.a*this.b,this.b*o.b)}
 mul(o){return new F(this.a*o.a,this.b*o.b)}
 div(o){return new F(this.a*o.b,this.b*o.a)}
 sq(){return this.mul(this)}
 gt(o){return this.a*o.b>o.a*this.b}
 eq(o){return this.a===o.a&&this.b===o.b}
 str(){return this.a+"/"+this.b}}
const one=new F(1),half=new F(1,2),zero=new F(0),four=new F(4),quarter=new F(1,4);
const cases=[[1,40,19,20,29,50,249,250],[1,20,99,100,13,25,9999,10000],[1,50,19,20,3,5,497,500]],margins=[];
for(const [s,S,l,L,t,T,a,A] of cases){const x=new F(s,S),lam=new F(l,L),b=new F(t,T),h=new F(a,A);
const v=new F(3,2).sub(four.mul(half.add(x).sq()).div(one.sub(x.sq())).div(lam));
const m1=v.sub(b.sq()),m2=h.mul(b).sub(half),m3=h.sq().sub(h.mul(b)).add(b.sq()).sub(new F(3,4));
if(!m1.gt(zero)||!b.sq().gt(quarter)||!m2.gt(zero)||!m3.gt(zero))throw Error("rational transfer");
margins.push({T:v.str(),TminusT0sq:m1.str(),atMinusHalf:m2.str(),cut:m3.str()})}
let pts=[];for(let i=0;i<4;i++)for(const sign of [-1n,1n]){let v=[0n,0n,0n,0n,200n];v[i]=sign*9999n;pts.push({v,d:10001n})}
for(const sign of [-1n,1n])pts.push({v:[25n,0n,0n,0n,sign*312n],d:313n});
let unit=0,pair=0,noAnti=0;for(let i=0;i<pts.length;i++){let x=pts[i];if(x.v.reduce((a,b)=>a+b*b,0n)!==x.d*x.d)throw Error("unit");unit++;
for(let j=i+1;j<pts.length;j++){let y=pts[j],dot=x.v.reduce((a,b,k)=>a+b*y.v[k],0n),den=x.d*y.d;if(2n*dot>den)throw Error("pair");pair++;if(dot===-den)throw Error("exact antipode");noAnti++}}
if(!new F(1,40).gt(new F(200,10001))||!new F(312,313).gt(new F(249,250)))throw Error("anchor cut");
console.log(JSON.stringify({rationalCases:margins,unitChecks:unit,pairChecks:pair,noAntipodeChecks:noAnti,normalizedGram:"I4"}));
