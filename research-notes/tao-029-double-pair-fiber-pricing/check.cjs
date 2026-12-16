function run(){
  const abs=x=>x<0n?-x:x;
  function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a||1n}
  class Q{
    constructor(n,d=1){n=BigInt(n);d=BigInt(d);if(!d)throw Error("denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}
    add(b){b=q(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}
    neg(){return new Q(-this.n,this.d)}
    sub(b){return this.add(q(b).neg())}
    mul(b){b=q(b);return new Q(this.n*b.n,this.d*b.d)}
    div(b){b=q(b);return new Q(this.n*b.d,this.d*b.n)}
    sq(){return this.mul(this)}
    cmp(b){b=q(b);let x=this.n*b.d-b.n*this.d;return x<0n?-1:x>0n?1:0}
    toString(){return this.d===1n?String(this.n):`${this.n}/${this.d}`}
  }
  const q=(n,d=1)=>n instanceof Q?n:new Q(n,d), sum=xs=>xs.reduce((a,b)=>a.add(b),q(0)), min=(a,b)=>a.cmp(b)<=0?a:b, max=(a,b)=>a.cmp(b)>=0?a:b;
  const ok=(t,m)=>{if(!t)throw Error(m)}, eq=(a,b)=>a.cmp(b)===0, half=q(1,2), zero=q(0);
  function det(m){if(!m.length)return q(1);return sum(m[0].map((x,j)=>x.mul(j%2?-1:1).mul(det(m.slice(1).map(r=>r.filter((_,k)=>j!==k))))))}
  function psd(m){for(let b=1;b<16;b++){let I=[0,1,2,3].filter(i=>b&(1<<i));if(det(I.map(i=>I.map(j=>m[i][j]))).cmp(0)<0)return false}return true}
  function gram(d,h,A,B,C,D){let G=Array.from({length:4},()=>Array(4).fill(q(1)));G[0][1]=G[1][0]=d.sub(1);G[2][3]=G[3][2]=h.sub(1);for(let i=0;i<2;i++)for(let j=0;j<2;j++){let s=i?-1:1,t=j?-1:1;G[i][j+2]=G[j+2][i]=A.add(B.mul(t)).add(C.mul(s)).add(D.mul(s*t))}return G}
  function dots(G){return [G[0][2],G[0][3],G[1][2],G[1][3]]}
  function phys(G){return psd(G)&&dots(G).every(x=>x.cmp(half)<=0)}
  function M(d,h,A,B,C,D){return [[d.div(2),zero,A,B],[zero,q(1).sub(d.div(2)),C,D],[A,C,h.div(2),zero],[B,D,zero,q(1).sub(h.div(2))]]}
  function P(t,k){if(!k)return q(1);let a=q(1),b=t;for(let j=1;j<k;j++)[a,b]=[b,t.mul(b).mul(2*j+3).sub(a.mul(j)).div(j+3)];return b}
  function value(z,A,B,C,D){return sum([z[0],z[1].mul(A),z[2].mul(A.sq()),z[3].mul(B.sq()),z[4].mul(C.sq()),z[5].mul(D.sq())])}
  function price(z,r){let [k,l,p,b,c,e]=z;ok(b.cmp(0)<=0&&c.cmp(0)<=0,"sign");if(e.cmp(0)>0){k=k.add(e.div(4));l=l.sub(e);p=p.add(e)}let xs=[r.neg(),r];if(p.cmp(0)<0){let t=l.neg().div(p.mul(2));if(t.cmp(r.neg())>=0&&t.cmp(r)<=0)xs.push(t)}const f=x=>k.add(l.mul(x)).add(p.mul(x.sq()));let A=xs.reduce((x,y)=>f(x).cmp(f(y))>=0?x:y);return [f(A),A,e.cmp(0)>0?half.sub(A):zero]}
  function upper(z,d,h,A){const [k,l,p,b,c,e]=z;const U=d.mul(h).div(4),V=q(2).sub(d).mul(q(2).sub(h)).div(4),W=half.sub(A).sq(),r=U.n?q(1).sub(A.sq().div(U)):q(1),J=max(zero,b).mul(d).mul(q(2).sub(h)).div(4).add(max(zero,c).mul(q(2).sub(d)).mul(h).div(4));const f=w=>e.mul(w).add(J.mul(min(r,q(1).sub(w.div(V)))));return k.add(l.mul(A)).add(p.mul(A.sq())).add([zero,W,min(W,V.mul(q(1).sub(r)))].map(f).reduce(max))}
  const counts={geometry:0,physical:0,rejected:0,cross:0,upper:0,sharp:0,attainment:0,curvature:0,strictImprovement:0};
  const roots=[36,30,20,15,9,5,0].map(x=>q(x,100));
  const zs=[[0,1,-200,-1,-2,-2],[0,20,1,-1,-2,10],[0,-1,-1000,-1,-1,-10],[1,5,100,3,-4,9],[0,-3,-7,20,15,-3]].map(z=>z.map(x=>q(x)));
  for(const r of roots)for(const s of roots){
    const d=r.sq(),h=s.sq(),a=r.mul(s).div(2);
    for(const z of zs)if(z[3].cmp(0)<=0&&z[4].cmp(0)<=0){const [v,A,D]=price(z,a);ok(phys(gram(d,h,A,zero,zero,D))&&eq(v,value(z,A,zero,zero,D)),"attainment");counts.attainment++}
    for(const x of [q(-1),q(-1,2),zero,q(1,2),q(1)]){
      const A=x.mul(a);
      const fixtures=[[zero,zero,zero],[zero,zero,half.sub(A).div(2)],[zero,zero,half.sub(A)],[q(1,50),q(-1,100),q(1,10)],[q(1,10),q(1,10),q(3,5)]];
      for(const [B,C,D] of fixtures){
        const G=gram(d,h,A,B,C,D),ds=dots(G),valid=phys(G);ok(valid===(psd(M(d,h,A,B,C,D))&&ds.every(t=>t.cmp(half)<=0)),"congruence");counts.geometry++;if(!valid){counts.rejected++;continue}counts.physical++;
        ok(eq(sum(ds),A.mul(4)),"linear");ok(eq(sum(ds.map(t=>t.sq())),sum([A.sq(),B.sq(),C.sq(),D.sq()]).mul(4)),"quadratic");counts.cross+=2;
        for(const z of zs){const v=value(z,A,B,C,D),u=upper(z,d,h,A);ok(v.cmp(u)<=0,"upper");counts.upper++;let old=z[0].add(z[1].mul(A)).add(z[2].mul(A.sq())).add(max(zero,z[3]).mul(d).mul(q(2).sub(h)).div(4)).add(max(zero,z[4]).mul(q(2).sub(d)).mul(h).div(4)).add(max(zero,z[5]).mul(q(2).sub(d)).mul(q(2).sub(h)).div(4));ok(u.cmp(old)<=0,"box comparison");if(u.cmp(old)<0)counts.strictImprovement++;if(z[3].cmp(0)<=0&&z[4].cmp(0)<=0){ok(v.cmp(price(z,a)[0])<=0,"sharp");counts.sharp++}}
        for(const [b3,b5] of [[1,0],[0,1],[-3,2],[2,-3]]){const f=t=>P(t,3).mul(b3).add(P(t,5).mul(b5));const L=q(21,2).mul(Math.abs(b3)).add(q(105).mul(Math.abs(b5)));const u=f(A.add(D)).add(f(A.sub(D))).mul(2).add(L.mul(2).mul(B.sq().add(C.sq())));ok(sum(ds.map(f)).cmp(u)<=0,"curvature");counts.curvature++}
      }
    }
  }
  const d=q(9,100),h=q(1,25),A=q(3,100),beta=q(-246820);
  const G0=gram(d,h,zero,zero,zero,zero),G1=gram(d,h,A,zero,zero,zero);
  ok(phys(G0)&&phys(G1),"negative control geometry");
  const loss=beta.mul(sum(dots(G0).map(t=>P(t,2))).sub(sum(dots(G1).map(t=>P(t,2)))));ok(eq(loss,q(111069,100)),"PSD multiplier loss");
  return {scope:"scoped exact rational regression; no archived compiler binding",counts,oldEndpointLoss:loss.toString()};
}
console.log(JSON.stringify(run(),null,2));
