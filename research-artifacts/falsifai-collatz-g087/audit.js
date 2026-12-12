"use strict";
function audit(){
 const assert=(b,m)=>{if(!b)throw Error(m)}, abs=a=>a<0n?-a:a, sg=a=>a<0n?-1n:1n, mod=(a,m)=>(a%m+m)%m;
 const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
 function eg(a,b){if(!b)return [a,1n,0n];const [g,x,y]=eg(b,a%b);return [g,y,x-(a/b)*y]}
 function pair(m,k,t,l){
  let b=(k*t+l)/m;assert(b*m===k*t+l,"lattice");
  const h=gcd(t,b);t/=h;b/=h;l/=h;
  const r=abs(t),sign=sg(t);if(r<2n)return null;
  const [g,x]=eg(mod(b,r),r);assert(g===1n,"primitive");
  let u=mod(-sign*x,r);if(2n*u>r)u-=r;
  const c=(b*u+sign)/t,v=m*c-k*u;
  assert(b*u-c*t===-sign,"det");
  assert(v*t===sign*m+l*u,"companion identity");
  assert(u!==0n&&2n*abs(u)<=r,"center");
  return [{t,b,l},{t:u,b:c,l:v}]
 }
 const counts={clocks:0,pairs:0,physical_masks:0,rank_checks:0,denominator_checks:0,pointwise_bezout_checks:0,companion_outside_small_box:0,huge_lattice_controls:0,negative_controls:0};
 let seed=123456789;
 const random=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};
 for(let M=32;M<=180;M++){
  const m=BigInt(M);
  let R=1;while(BigInt(R+1)**8n<=m**3n)R++;
  for(let K=Math.floor(19*M/12)+1;5*K<8*M;K++){
   const k=BigInt(K),s=2n*m-k,D=2n**k-3n**m;
   if(D<=0n||gcd(k,m)!==1n)continue;
   counts.clocks++;
   let best;
   for(let T=-R;T<=R;T++){if(!T)continue;let t=BigInt(T),l=mod(t*s,m);if(!best||l<best.l)best={t,l};}
   const p=pair(m,k,best.t,best.l);
   if(!p||abs(p[0].t)<4n||p[0].l*abs(p[0].t)>=m||p[1].l<=0n||500n*p[1].l>=153n*m||500n*p[0].l>=153n*m)continue;
   const C=p.map(({t,b})=>abs(2n**abs(b)-3n**abs(t)));
   assert(gcd(C[0],C[1])===1n,"coprime multipliers");
   counts.pairs++;
   if(p[1].l**8n>=m**5n)counts.companion_outside_small_box++;
   let rho=Array.from({length:M},(_,i)=>Number(mod(BigInt(i)+s,m))),d=rho.map((j,i)=>Number((k+BigInt(j-i))/m));
   for(let sample=0;sample<4;sample++){
    let e=Array.from({length:M},(_,i)=>i>0&&500*i<347*M&&sample>0&&random()%3===0?1:0);
    let changed=true;while(changed){changed=false;for(let i=0;i<M;i++)if(e[i]&&d[i]===1&&!e[rho[i]]){e[i]=0;changed=true;}}
    let f=e.map(x=>BigInt(1+x)),F=0n,A=0n,i=0;
    for(let h=0;h<M;h++){F=3n*F+2n**A*f[i];A+=BigInt(d[i]);i=rho[i];}
    assert(i===0&&A===k,"clock");
    let Y=Array(M);Y[0]=F;i=0;
    for(let h=0;h<M;h++){let num=3n*Y[i]+D*f[i],den=2n**BigInt(d[i]),j=rho[i];assert(num%den===0n,"rational recurrence");if(j===0)assert(num/den===Y[0],"closure");else Y[j]=num/den;i=j;}
    const delta=D/gcd(D,Y[0]);counts.physical_masks++;
    for(let j=0;j<M;j++){
     assert(D/gcd(D,Y[j])===delta,"common denom");
     let right=[],signed=[];
     for(let a=0;a<2;a++){
      const {t,b,l}=p[a],r=abs(t),B=abs(b),i=Number(mod(BigInt(j)-l,m)),w=BigInt(i)+l>=m?1n:0n;
      const G=2n**w*Y[i]-Y[j],E=2n**w*f[i]-f[j];
      assert(E>=-1n&&E<=1n,"sign");
      const j2=rho[j],i2=Number(mod(BigInt(j2)-l,m)),w2=BigInt(i2)+l>=m?1n:0n,G2=2n**w2*Y[i2]-Y[j2];
      assert(2n**BigInt(d[j])*G2===3n*G+D*E,"gap recurrence");
      const dg=D/gcd(D,G);assert(dg===delta/gcd(delta,C[a]),"denom");
      let pos=t>0n?i:j,FF=0n,KK=0n;
      for(let h=0n;h<r;h++){FF=3n*FF+2n**KK*f[pos];KK+=BigInt(d[pos]);pos=rho[pos]}
      let S,H;
      if(t>0n){assert(pos===j&&KK+w===B,"positive stride");S=2n**B-3n**r;H=3n**r*G+2n**w*FF*D}
      else{assert(pos===i&&KK===B+w,"negative stride");S=3n**r-2n**B;H=2n**B*G-FF*D}
      assert(S*Y[j]===H,"pointwise binding");signed.push(S);right.push(H);
      counts.rank_checks++;counts.denominator_checks++;
     }
     const [gg,x,z]=eg(abs(signed[0]),abs(signed[1]));assert(gg===1n,"bezout");
     assert(x*sg(signed[0])*right[0]+z*sg(signed[1])*right[1]===Y[j],"pointwise inverse");
     counts.pointwise_bezout_checks++;
    }
   }
  }
 }
 // Synthetic large lattice controls, deliberately not exceptional logarithmic clocks.
 for(const J of [64n,128n,512n,32768n]){
  const m=2n**J;
  for(const [r,b] of [[5n,8n],[12n,19n],[17n,27n],[53n,84n]]){
   let k=(b*m-1n)/r;if(k%2n===0n)k--;
   let l=b*m-r*k;
   if(12n*k<=19n*m||5n*k>=8n*m)continue;
   const p=pair(m,k,r,l);assert(p!==null,"huge primitive");
   assert(p[0].l**8n<m**5n&&abs(p[0].t)**8n<=m**3n,"huge first");
   assert(p[1].l>0n&&500n*p[1].l<153n*m&&abs(p[1].t)**8n<=m**3n,"huge companion");
   assert(p[1].l**8n>=m**5n,"outside symmetric box");
   counts.huge_lattice_controls++;
  }
 }
 assert(gcd(abs(2n**5n-3n**3n),abs(2n**10n-3n**6n))===5n,"parallel countercontrol");
 counts.negative_controls++;
 return counts;
}
console.log(JSON.stringify(audit(), null, 2));
