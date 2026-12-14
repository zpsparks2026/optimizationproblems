"use strict";
// Minimal independent exact rational arithmetic, no external dependencies.
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
class Q{
 constructor(n,d=1n){if(n instanceof Q){this.n=n.n;this.d=n.d;return}if(typeof n==="string"&&n.includes("/"))[n,d]=n.split("/");n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero denominator");if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}
 add(x){x=q(x);return new Q(this.n*x.d+x.n*this.d,this.d*x.d)} neg(){return new Q(-this.n,this.d)} sub(x){return this.add(q(x).neg())} mul(x){x=q(x);return new Q(this.n*x.n,this.d*x.d)} div(x){x=q(x);return new Q(this.n*x.d,this.d*x.n)}
 cmp(x){x=q(x);const a=this.n*x.d-x.n*this.d;return a<0n?-1:a>0n?1:0} abs(){return this.n<0n?this.neg():this} pow(n){return new Q(this.n**BigInt(n),this.d**BigInt(n))} toString(){return this.n+"/"+this.d}
}
const q=x=>x instanceof Q?x:new Q(x),ck=(x,m)=>{if(!x)throw Error(m)};
// Rational support cuts and refined case-I shell covers; no global separator.
function run(A){
 const {q,ck}=A, H=["5/12","427/1000","217/500","9/20","1/2"].map(q), e=q("1/11000"), anchor=["-7/8","-1/4","1/8"].map(q), 
 U1=["702/1000","698/1000","694/1000","687/1000"].map(q),
 U3=["777/1000","769/1000","764/1000","753/1000"].map(q),
 W1=[[22,-11,10],[26,-13,12],[25,-12,12],[29,-14,14]],
 W3=[[9,0,13],[17,0,24],[15,0,21],[14,0,19]],
 max=(a,b)=>a.cmp(b)>=0?a:b, min=(a,b)=>a.cmp(b)<=0?a:b,
 sum=a=>a.reduce((s,x)=>s.add(x),q(0)),
 det=M=>M.length===0?q(1):sum(M[0].map((v,j)=>v.mul(j%2?-1:1).mul(det(M.slice(1).map(row=>row.filter((_,i)=>i!==j)))))),
 matrix=(a,x)=>[[q(1),a[0],a[1],x[0].neg()],[a[0],q(1),a[2],x[1]],[a[1],a[2],q(1),x[2].neg()],[x[0].neg(),x[1],x[2].neg(),q(1)]],
 ld=M=>M.map((_,i)=>det(M.slice(0,i+1).map(row=>row.slice(0,i+1)))),
 psd=M=>Array.from({length:15},(_,i)=>i+1).every(mask=>{const I=[0,1,2,3].filter(k=>mask>>k&1);return det(I.map(i=>I.map(j=>M[i][j]))).cmp(0)>=0}),
 shift=(M,v)=>M.map((r,i)=>r.map((x,j)=>i===j?x.sub(v):x)),
 edges=(a,x)=>[a[0],a[1],x[0].neg(),a[2],x[1],x[2].neg()],
 cuts=["-4312/5000","-87/100","-9/10","-19/20","-97/100","-99/100","-199/200","-1"].map(q),
 flags=(a,x)=>edges(a,x).map(v=>cuts.map(c=>+(v.cmp(c)<=0)).join("")).join(","),
 expectedFlags="11000000,00000000,00000000,00000000,00000000,00000000",
 ceilQ=(v,d)=>{v=q(v).mul(d);return (v.n+v.d-1n)/v.d},floorQ=(v,d)=>{v=q(v).mul(d);return v.n/v.d},
 round=(x,step)=>{let t=x.div(step),k=t.n<0n?-((-2n*t.n+t.d)/(2n*t.d)):(2n*t.n+t.d)/(2n*t.d);return step.mul(k)},
 abs=x=>q(x).abs(), str=a=>a.map(String), rdata=[],caps=[],counts=[],controls=[];
 let checks=0,rounded=0,types=0,actualColumns=0,physical=0;
 // Signed anchor matrix has centers (+7/8,-1/4,-1/8).
 function variance(w){
  let [a,b,c]=w.map(q);
  return a.pow(2).add(b.pow(2)).add(c.pow(2)).add(a.mul(b).mul("7/4")).sub(a.mul(c).div(2)).sub(b.mul(c).div(4)).add(e.mul(2).mul(sum([abs(a.mul(b)),abs(a.mul(c)),abs(b.mul(c))])));
 }
 function capCheck(j,k,u,w){
  let [a,b,c]=w.map(q),lower=k===0?a.mul(u).add(b.div(2)).add(c.mul(H[j])):c.mul(u).add(b.div(2)).add(a.mul(H[j]));
  let gap=lower.pow(2).sub(variance(w));
  return {lower,gap,ok:lower.cmp(0)>0&&gap.cmp(0)>0};
 }
 for(let j=0;j<4;j++){
  const h=H[j], capsHere=[];
  for(const [k,u,w] of [[0,U1[j],W1[j]],[2,U3[j],W3[j]]]){
   let g=capCheck(j,k,u,w);ck(g.ok,"support cap");checks++;
   // The nearby too-small cap is deliberately not certified by this direction.
   let bad=capCheck(j,k,u.sub("2/1000"),w);ck(!bad.ok,"overstrong control");controls.push([j,k,String(bad.gap)]);
   capsHere.push({k,u:String(u),w,lower:String(g.lower),gap:String(g.gap)});
  }caps.push(capsHere);
  for(let k of j===3?[-1]:[0,1,2]){
   let upper=[U1[j],q("1/2"),U3[j]], r=h.add(H[j+1]).div(2);
   if(k>=0)upper[k]=H[j+1];
   let theta=q(k===1||k===-1?"9/10":1);
   let ref=upper.map(u=>r.add(h.add(u).div(2).sub(r).mul(theta)));
   let eig=ld(shift(matrix(anchor,ref),q("1/50")));
   ck(eig.every(v=>v.cmp(0)>0),"reference not >1/50");checks+=4;
   let err=ref.map((v,i)=>max(v.sub(h),upper[i].sub(v)).add("1/400"));
   ck(ref.every(v=>v.sub(h).cmp("1/400")>0)&&q("1/2").sub(ref[1]).cmp("1/400")>0,"lower/contact margin");
   if(k>=0)ck(H[j+1].sub(ref[k]).cmp("1/400")>0,"strict upper margin");
   ck(flags(anchor,ref)===expectedFlags,"typed flags");checks+=3;
   rdata.push({shell:j,small:k,upper:str(upper),reference:str(ref),theta:String(theta),leadingMinors:str(eig),errors:str(err)});
   // Independent exact interpolation/rounding tests, including all 27 anchor box corners/centers.
   for(let a=-1;a<=1;a++)for(let b=-1;b<=1;b++)for(let c=-1;c<=1;c++){
    const at=anchor.map((v,i)=>v.add(e.mul([a,b,c][i])));
    // Include lower boundary and all grid-box corners that are physically realizable.
    const samples=[ref,Array(3).fill(h),...Array.from({length:8},(_,mask)=>upper.map((u,i)=>mask>>i&1?u:h))];
    for(const x of samples){
     if(k>=0&&x[k].cmp(H[j+1])>=0)continue;
     if(!psd(matrix(at,x)))continue;physical++;
     ck(x[0].cmp(U1[j])<=0&&x[2].cmp(U3[j])<=0,"physical cap violation");checks++;
     ck(flags(at,x)===expectedFlags,"original flag");types++;
     for(const m of [1,2,5,11]){
      let inv=q(1).div(m), an=at.map((v,i)=>anchor[i].add(round(v.sub(anchor[i]).mul(q(1).sub(inv)),e.mul(inv)))),
      xn=x.map((v,i)=>round(v.mul(q(1).sub(inv)).add(ref[i].mul(inv)),q(1).div(200*m)));
      ck(ld(shift(matrix(an,xn),q(1).div(80*m))).every(v=>v.cmp(0)>0),"refined PD");
      ck(an.every((v,i)=>abs(v.sub(at[i])).cmp(e.mul(3).div(2*m))<=0),"anchor error");
      ck(xn.every((v,i)=>v.cmp(h)>=0&&abs(v.sub(x[i])).cmp(err[i].div(m))<=0)&&xn[1].cmp("1/2")<=0,"tail bounds");
      if(k>=0)ck(xn[k].cmp(H[j+1])<0,"shell escape");
      ck(flags(an,xn)===expectedFlags,"rounded flags");types++;checks+=5;rounded++;
     }
    }
   }

  }
  // Full cumulative m=1 mesh at h; count narrowed vs unbounded candidate boxes,
  // independently check exact physical counts using Schur numerator for every anchor.
  let low=ceilQ(h,200),hi1=floorQ(U1[j],200),hi3=floorQ(U3[j],200),D=11000n,d=200n;
  let old=(d-low+1n)**2n*(d/2n-low+1n),newC=(hi1-low+1n)*(hi3-low+1n)*(d/2n-low+1n);
  let exact=0n,rank3=0n;
  for(let i=-1n;i<=1n;i++)for(let k=-1n;k<=1n;k++)for(let l=-1n;l<=1n;l++){
   let p=-9625n+i,b=-2750n+k,c=1375n+l;
   let A0=D*D-c*c,B0=D*D-b*b,E=D*D-p*p,F=b*c-D*p,G=p*c-D*b,J=p*b-D*c,det=D*A0+p*F+b*G,cap=det*d*d;
   ck(E>0n&&det>0n&&2n*E*low+2n*G*low-J*d>0n,"Schur monotonic");
   for(let a=low;a<=hi1;a++)for(let y=low;y<=d/2n;y++){
    let p0=A0*a*a+B0*y*y-2n*F*a*y,p1=2n*(G*a-J*y),f=z=>D*(p0+p1*z+E*z*z);
    if(f(low)>cap)continue;
    let L=low,R=hi3;while(L<R){let z=(L+R+1n)/2n;if(f(z)<=cap)L=z;else R=z-1n}
    exact+=L-low+1n;if(f(L)===cap)rank3++;
   }
  }
  counts.push({shell:j,oldCandidatesPerAnchor:String(old),newCandidatesPerAnchor:String(newC),cumulativePhysical:String(exact),cumulativeRank3:String(rank3)});
 }
 const expected=[206885,93625,242754,480514], diff=counts.map((v,i)=>Number(v.cumulativePhysical)-(i<3?Number(counts[i+1].cumulativePhysical):0));
 ck(JSON.stringify(diff)===JSON.stringify(expected),"original mesh counts");checks+=4;
 ck(rdata.every(r=>r.errors.every(x=>q(x).cmp("201/1000")<0)),"uniform refined error");checks++;
 return {scope:"exact case-I B shell support, stratified mesh cover, typed flags; no global separator",caps,regions:rdata,counts,physicalShellCounts:diff,physical,rounded,checks,types,actualColumns,controls,maxTailError:String(rdata.flatMap(r=>r.errors).map(q).reduce(max)),anchorError:"3/(22000m)",pdMargin:"1/(80m)"};
}

module.exports=()=>run({q,ck,Q});
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(module.exports(),null,2));
