class F {
constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let a=n<0n?-n:n,b=d;while(b){[a,b]=[b,a%b]}this.n=n/a;this.d=d/a}
add(b){b=f(b);return new F(this.n*b.d+b.n*this.d,this.d*b.d)}
neg(){return new F(-this.n,this.d)}
sub(b){return this.add(f(b).neg())}
mul(b){b=f(b);return new F(this.n*b.n,this.d*b.d)}
div(b){b=f(b);return new F(this.n*b.d,this.d*b.n)}
sq(){return this.mul(this)}
cmp(b){b=f(b);const n=this.n*b.d-b.n*this.d;return n<0n?-1:n>0n?1:0}
s(){return this.n+"/"+this.d}
}

function f(x,d=1){return x instanceof F?x:new F(x,d)}

function run(){
const C={constant:0,cubic:0,derivatives:0,weak_witnesses:0,strict_witnesses:0,quadratic_partitions:0,mixed_graph_rows:0,boundary_controls:0,d5_pairs:0,mutation_controls:0};
const A=(ok,k)=>{if(!ok)throw Error(k);C[k]++};
const L=f(9,16),s=f(5,37),a=f(5,6),half=f(1,2),one=f(1);
const coeff=[a.mul(2).sub(s).div(3).sub(a.sq().mul(s)),f(3,5).add(a.sq()).sub(a.mul(s).mul(2)),a.mul(2).sub(s).mul(f(2,3)),f(2,5)];
A(coeff.map(x=>x.s()).join(",")==="5/12,7121/6660,340/333,2/5","constant");
A(one.add(a).sq().mul(one.sub(s)).div(coeff[0]).s()==="3872/555","constant");A(f(3872,555).cmp(7)<0,"constant");
const Ab=f(16,27).add(f(25,576));A(Ab.s()==="1099/1728","constant");
const margin=f(-17,96).mul(one.sub(Ab)).add(f(5,64).mul(f(37,48)));A(margin.s()==="-703/165888","constant");
for(let i=-100;i<=100;i++){let x=f(i,100);let vals=[one,x,x.sq().mul(3).sub(1).div(2),x.sq().mul(x).mul(5).sub(x.mul(3)).div(2)];let value=coeff.reduce((z,c,j)=>z.add(c.mul(vals[j])),f(0));A(value.cmp(x.add(a).sq().mul(x.sub(s)))===0,"cubic");if(x.cmp(s)<=0)A(value.cmp(0)<=0,"cubic")}
function p(t,a,b){return a[0].mul(b[0]).add(a[1].mul(b[1])).sub(t.mul(a[0].mul(b[1]).add(a[1].mul(b[0])))).div(one.sub(t.sq()))}
function cap(q,strict){let le=(b)=>q.cmp(b)<(strict?0:1);if(le(half))return 6;for(let m=4;m>=1;m--)if(le(f(m+1,2*m)))return m;return 0}
function rankPSD(M){let v=M.map(row=>row.slice());let r=0;for(let i=0;i<v.length;i++){if(v[i][i].cmp(0)<0)throw Error("not PSD");if(v[i][i].cmp(0)===0){if(v[i].slice(i).some(x=>x.cmp(0)!==0))throw Error("zero pivot cross");continue}r++;for(let j=i+1;j<v.length;j++)for(let k=i+1;k<v.length;k++)v[j][k]=v[j][k].sub(v[j][i].mul(v[i][k]).div(v[i][i]))}return r}
function witness(t,h,k,m){let q=p(t,[h,k],[h,k]);if(!m)return;let M=Array.from({length:m+2},(_,i)=>Array.from({length:m+2},(_,j)=>{if(i===j)return one;if(i<2&&j<2)return t;if(i<2||j<2)return (Math.min(i,j)===0?h:k).neg();let dot=m===6?(Math.floor((i-2)/2)===Math.floor((j-2)/2)?f(-1):f(0)):f(-1,m-1);return q.add(one.sub(q).mul(dot))}));if(M.some((row,i)=>row.some((x,j)=>i!==j&&x.cmp(half)>0)))throw Error("pair bound");if(rankPSD(M)>5)throw Error("rank")}
const grid=[L,f(3,5),f(5,8),f(2,3),f(3,4),f(4,5),one];
for(let ti=-18;ti<=10;ti++){let t=f(ti,20);for(let h of grid)for(let k of grid){let q=p(t,[h,k],[h,k]);for(let c of [half,f(5,8),f(2,3),f(3,4),one]){let polynomial=c.mul(t.sq()).sub(h.mul(k).mul(t).mul(2)).add(h.sq()).add(k.sq()).sub(c);A(polynomial.cmp(0)===q.cmp(c),"quadratic_partitions")}
let m=cap(q,false);witness(t,h,k,m);A(true,"weak_witnesses");
for(let mask of [1,2,3]){let n=cap(q,true);if(!n)continue;let eps=f(1,128);let found=false;for(let tries=0;tries<40;tries++,eps=eps.div(2)){let H=h.add(mask&1?eps:0),K=k.add(mask&2?eps:0);if(H.cmp(1)>0||K.cmp(1)>0||cap(p(t,[H,K],[H,K]),false)<n)continue;witness(t,H,K,n);found=true;break}A(found,"strict_witnesses")}
}}
let hs=[L,f(3,5),f(5,8),f(2,3),f(3,4),f(4,5),one];for(let ti=5;ti<=10;ti++){let t=f(ti,20);for(let x of hs)for(let y of hs)for(let z of hs)for(let w of hs){let a=[x,y],b=[z,w],P=p(t,a,b);if(P.cmp(half)>0)continue;let A0=p(t,a,a),B0=p(t,b,b);A(A0.cmp(Ab)<=0&&B0.cmp(Ab)<=0,"derivatives");for(let i of [0,1]){let j=1-i;let d=b[i].sub(t.mul(b[j])).neg().mul(one.sub(A0)).add(half.sub(P).mul(a[i].sub(t.mul(a[j]))));A(d.cmp(margin)<=0,"derivatives")}}}
let q0=p(f(17,64),[L,L],[L,L]);A(q0.cmp(half)===0&&cap(q0,false)===6&&cap(q0,true)===4,"boundary_controls");
let q1=p(half,[f(3,5),f(4,5)],[f(3,5),f(4,5)]);A(q1.s()==="52/75"&&cap(q1,false)===2,"boundary_controls");A(cap(one,false)===1&&cap(one,true)===0,"boundary_controls");
for(let code=0;code<1024;code++){let N=7,n=N-2;let a=Array.from({length:n},(_,j)=>(code>>j)&1),b=Array.from({length:n},(_,j)=>(code>>(j+n))&1),d=a.map((x,j)=>x|b[j]),I=a.map((x,j)=>x&b[j]);let sum=x=>x.reduce((z,w)=>z+w,0);let cA=sum(a),cB=sum(b),cD=sum(d);let M0=cD,MB=cB;let r=0,v=0;for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){r+=(M0-1)*(a[x]+a[y])-(N-3)*(a[x]*d[y]+a[y]*d[x]);v+=MB*(a[x]+a[y])-I[x]-I[y]-(N-3)*(a[x]*b[y]+a[y]*b[x])}A(r===(N-3)*cA*(M0-cD)&&v===(N-3)*cA*(MB-cB),"mixed_graph_rows")}
let roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let a of [-1,1])for(let b of [-1,1]){let v=[0,0,0,0,0];v[i]=a;v[j]=b;roots.push(v)}if(roots.length!==40)throw Error("D5");for(let i=0;i<40;i++)for(let j=i+1;j<40;j++)A(roots[i].reduce((z,x,k)=>z+x*roots[j][k],0)<=1,"d5_pairs");
A(f(3872,555).cmp(6)>0,"mutation_controls");A(cap(q0,true)!==6,"mutation_controls");let reject=false;try{rankPSD([[one,f(2)],[f(2),one]])}catch{reject=true}A(reject,"mutation_controls");
return C;
}

console.log(JSON.stringify(run(),null,2));
