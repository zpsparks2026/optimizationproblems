// Supplemental exact BigInt regression; rational cycles, not a universal proof or native verification.
let cycles=0,states=0,zeros=0,nonrung=0,slack=0,seams=0;
const pow=(a,b)=>a**BigInt(b), ceil=n=>n===0?0:pow(3n,n).toString(2).length;
for(let r=2;r<=8;r++)for(let id=0;id<3**r;id++){
 let z=id,v=[],s=0;for(let t=0;t<r;t++){let b=1+z%3;v.push(b);s+=b;z=Math.floor(z/3)}
 const D=pow(2n,s)-pow(3n,r);if(D<=0n)continue;
 let K=0,A=0n;for(let t=0;t<r;t++){A+=pow(3n,r-1-t)*pow(2n,K);K+=v[t]}
 let a=[A];for(let t=0;t<r;t++){let b=3n*a[t]+D,den=pow(2n,v[t]);if(b%den!==0n)throw Error("noninteger numerator");a.push(b/den)}
 if(a[r]!==A)throw Error("cycle");a.pop();let k=0;for(let t=1;t<r;t++)if(a[t]<a[k])k=t;
 let x=a[k];a=a.slice(k).concat(a.slice(0,k));v=v.slice(k).concat(v.slice(0,k));
 K=0;let dprev=null,B=0n,Sum=0n;
 for(let t=0;t<r;t++){
  let U=s-ceil(r-t),d=U-K;if(d<0)throw Error("negative");if(dprev!==null&&d>dprev+1)throw Error("growth");
  let suf=pow(2n,s-K)*x-pow(3n,r-t)*a[t];if(suf<=0n||suf%D!==0n)throw Error("suffix");
  if(d===0){if(a[t]>=2n*x)throw Error("zero cap");zeros++}
  B+=pow(3n,r-1-t)*pow(2n,U);Sum+=pow(3n,r-1-t)*pow(2n,K);states++;dprev=d;K+=v[t]
 }
 if(Sum!==x||B<x)throw Error("identity");if(B>x)slack++;if(s>ceil(r))nonrung++;cycles++;
 if(K!==s)throw Error("seam");seams++;
}
console.log({cycles,states,zeros,nonrung,slack,seams});
// Expected: 9019, 67856, 4407, 8104, 9010, 9019.
