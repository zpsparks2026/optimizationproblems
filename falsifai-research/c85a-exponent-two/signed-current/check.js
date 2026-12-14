function check(){
const abs=n=>n<0n?-n:n;const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){let r=a%b;a=b;b=r}return a||1n};
class Q{constructor(n,d=1){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero denominator");if(d<0n){n=-n;d=-d}const g=gcd(n,d);this.n=n/g;this.d=d/g}add(b){return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}sub(b){return this.add(new Q(-b.n,b.d))}mul(b){return new Q(this.n*b.n,this.d*b.d)}div(b){return new Q(this.n*b.d,this.d*b.n)}eq(b){return this.n===b.n&&this.d===b.d}le(b){return this.n*b.d<=b.n*this.d}abs(){return new Q(abs(this.n),this.d)}}
const q=(n,d=1)=>new Q(n,d),zero=q(0),one=q(1),sum=a=>a.reduce((x,y)=>x.add(y),zero),assert=(v,s)=>{if(!v)throw Error(s)};let recurrence=0, moments=0, badDerivative=0, potential=0, anti=0, telescope=0;
function mat(n,f){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)))}
function mul(A,B){return mat(A.length,(i,j)=>sum(A[i].map((x,k)=>x.mul(B[k][j]))))}
for(let m=2;m<=6;m++)for(let seed=0;seed<35;seed++)for(let sig of [-1,1])for(let t of [q(-1,4),zero,q(1,4)]){
 const all=Array.from({length:17},(_,i)=>i-8);const picked=[];for(let j=0;j<=m;j++){let ix=(seed*7+j*5+j*j)%all.length;while(picked.includes(all[ix]))ix=(ix+1)%all.length;picked.push(all[ix])}const a=picked.map(x=>q(x));const n=m+1;
 const alpha=[q(-sig*m,m-1),...Array(m).fill(q(sig,m-1))];const B=mat(n,(i,j)=>i===0&&j>0?one:j===0&&i>0?alpha[i].mul(a[i].sub(a[0])):zero);
 const G=[mat(n,(i,j)=>i===j?one:zero)],L=[a];
 for(let k=1;k<=4;k++){const P=mul(B,G[k-1]);L.push(P.map((r,i)=>r[i]));G.push(mat(n,(i,j)=>{if(i===j)return zero;let z=P[i][j];for(let r=1;r<k;r++)z=z.sub(G[k-r][i][j].mul(L[r][j]));if(k>=3)z=z.sub(t.mul(q(k-2)).mul(G[k-2][i][j]));return z.div(a[j].sub(a[i]))}))}
 const W=sum(a.slice(1).map(b=>one.div(b.sub(a[0]))));const c=q(m,(m-1)**2).add(t.mul(q(sig,m-1)));const cp=q(m,(m-1)**2).sub(t.mul(q(sig,m-1)));
 assert(L[4][0].eq(cp.mul(W)),"center");recurrence++;
 let weighted=zero,childWeighted=zero;
 for(let j=1;j<n;j++){const reciprocal=sum(a.slice(1).filter((_,i)=>i+1!==j).map(b=>one.div(a[j].sub(b))));const leaf=q(1,(m-1)**2).mul(reciprocal).sub(c.div(a[j].sub(a[0])));assert(leaf.eq(L[4][j]),"leaf");recurrence++;
 const child=q(seed-j,7);const delta=leaf.sub(c.mul(child));weighted=weighted.add(a[j].mul(delta.div(c)));childWeighted=childWeighted.add(a[j].mul(child));
 if(t.n!==0n&&!cp.eq(c)&&W.n!==0n){assert(!L[4][0].eq(c.mul(W)),"wrong derivative");badDerivative++}
 }
 const R=q(m).sub(q(m*(m-1),2).div(q(m).add(t.mul(q(sig*(m-1))))));
 assert(weighted.eq(zero.sub(R).sub(a[0].mul(W)).sub(childWeighted)),"weighted identity");moments++;
}
const min=q(2,5),max=q(12,25),beta=q(17,4);
for(let d=1;d<=150;d++)for(let n=1;n<=d;n++){const x=q(n,d);if(!min.le(x))continue;const val=one.sub(x).mul(one.div(x).sub(beta.mul(x)).abs());assert(val.le(max),"potential envelope");potential++}
assert(q(79,64).sub(q(443,16).mul(q(443,16)).div(q(1530))).n>0n,"square discriminant");
for(let a=-20;a<=20;a++)for(let b=-20;b<=20;b++){if(a===b)continue;const A=q(a,40),B=q(b,40);const H=A.add(B).div(B.sub(A));const rev=B.add(A).div(A.sub(B));assert(H.add(rev).eq(zero),"antisym");anti++;const F=A.div(B.sub(A));assert(F.eq(H.sub(one).div(q(2))),"H relation")}
for(let seed=0;seed<100;seed++){let p=zero,start=q(seed%21-10,20),last=start;for(let k=0;k<50;k++){const next=q((seed*7+k*11)%21-10,20);p=p.add(beta.mul(next.mul(next).sub(last.mul(last))));last=next}assert(p.eq(beta.mul(last.mul(last).sub(start.mul(start)))),"telescoping");telescope++}
return {recurrence,moments,badDerivative,potential,anti,telescope,scope:"exact rational supplemental checks; continuum envelope by analytical proof, not sampled enumeration"};
}
console.log(JSON.stringify(check(), null, 2));
