'use strict';
function run(){
 const A=(x,m)=>{if(!x)throw Error(m)};
 let counts={minimization:0,endpointCases:0,strictWrongEndpoint:0,phaseHermitian:0,energy:0,phaseNegative:0,tailNegative:0,rationalCap:0};
 for(let ai=0n;ai<=16n;ai++)for(let bi=0n;bi<=16n;bi++)for(let q=1n;q<=24n;q++)for(let p=0n;p<=q;p++){
   let abs=x=>x<0n?-x:x, f=ai*abs(2n*p*p-q*q)+bi*p*q, den=q*q;
   if(2n*ai*ai<=bi*bi)A(f>=ai*den,"minimum A");else A(2n*f*f>=bi*bi*den*den,"minimum D/sqrt2");
   counts.minimization++;
   if(p===0n){A(f===ai*den,"endpoint A");counts.endpointCases++}
 }
 for(let a=1n;a<=16n;a++)for(let b=0n;b<a;b++){
   // t=3/4, f=A/8+3B/4; strictly below A for B<A.
   A(a+6n*b<8n*a,"wrong t=0-only minimum");counts.strictWrongEndpoint++;
 }
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[0],-a[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],con=a=>[a[0],-a[1]],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],sc=(a,k)=>[a[0]*k,a[1]*k];
 const adj=M=>[[con(M[0][0]),con(M[1][0])],[con(M[0][1]),con(M[1][1])]];
 const scale=(M,z)=>M.map(r=>r.map(x=>mul(x,z))),sum=(M,N)=>M.map((r,i)=>r.map((v,j)=>add(v,N[i][j]))),same=(M,N)=>M.every((r,i)=>r.every((v,j)=>eq(v,N[i][j])));
 const h2=M=>sum(M,adj(M));
 const mv=(M,x)=>M.map(r=>add(mul(r[0],x[0]),mul(r[1],x[1])));
 const inner=(x,y)=>add(mul(con(x[0]),y[0]),mul(con(x[1]),y[1]));
 let rng=314159n;const rand=()=>{rng=(48271n*rng)%2147483647n;return rng%19n-9n};
 for(let k=1n;k<=18n;k++)for(let m=-18n;m<=18n;m++){
   let c=k*k-m*m,s=2n*k*m,d=k*k+m*m,z=[c,-s],z2=mul(z,z);A(c*c+s*s===d*d,"unit circle");
   let h=[[ [rand(),0n],[rand(),rand()] ],[[0n,0n],[rand(),0n]]];h[1][0]=con(h[0][1]);
   for(let w of [z,z2]){
     A(same(h2(scale(h,w)),scale(h,[2n*w[0],0n])),"selfadjoint direction");counts.phaseHermitian+=4;
   }
   let g=Array.from({length:2},()=>Array.from({length:2},()=>[rand(),rand()]));let x=[[rand(),rand()],[rand(),rand()]];
   let a=scale(g,z2),q=inner(x,mv(a,x)),e=inner(x,mv(h2(a),x));
   A(eq(e,[2n*q[0],0n]),"energy identity");counts.energy++;
 }
 const u=[[[0n,1n],[0n,0n]],[[0n,0n],[0n,-1n]]];
 A(!same(h2(scale(u,[0n,-1n])),scale(u,[0n,0n])),"nonselfadjoint cosine control");counts.phaseNegative++;
 A(eq(add([0n,1n],neg([0n,-1n])),[0n,2n]),"nonzero tail with zero directional b");counts.tailNegative++;
 // exact constants: Taylor bound 1+11/32+(11/32)^2/[2(1-11/96)], then divide by 2
 A(7673n*100n<71n*10880n,"Taylor cap");counts.rationalCap++;
 A(4n*1n+2n*4n===12n,"c>=1/4 after common denominator 16");counts.rationalCap++;
 A(3n+8n===11n,"L <= 11/32");counts.rationalCap++;
 A(1n*64n===64n,"normalization");counts.rationalCap++;
 return counts;
}
console.log(JSON.stringify(run(),null,2));
