"use strict";
function replay(){
 const assert=(v,m)=>{if(!v)throw Error(m)}, moments=x=>[2n,3n,4n].map(k=>x.reduce((s,v)=>s+v**k,0n));
 function verify([u,v,w]){const A=500n*w-39n*u*u;return 30n*w>=7n*u*u&&20n*w<=13n*u*u&&20n*v*v<=9n*u**3n&&A>=0n&&A*A>=425n**2n*u*v*v}
 let count=0;for(let a=-6n;a<=6n;a++)for(let b=-6n;b<=6n;b++)for(let c=-6n;c<=6n;c++)for(let d=-6n;d<=6n;d++){const e=-a-b-c-d;if(e< -6n||e>6n)continue;assert(verify(moments([a,b,c,d,e])),"integer spectrum");count++}
 const p14=moments([4n,-1n,-1n,-1n,-1n]),p23=moments([3n,3n,-2n,-2n,-2n]);
 assert(20n*p14[2]===13n*p14[0]**2n&&20n*p14[1]**2n===9n*p14[0]**3n&&30n*p23[2]===7n*p23[0]**2n,"sharp");
 const endpointChecks=[[13n,20n,9n,20n],[7n,30n,1n,30n]].map(([kn,kd,sn,sd])=>{const A=500n*kn-39n*kd;const gap=A*A*sd-425n**2n*kd*kd*sn;assert(A>0n&&gap>0n,"endpoint");return{A:String(A),gap:String(gap)}});
 const negativeControls=[25n*p14[2]>16n*p14[0]**2n,25n*p23[2]<6n*p23[0]**2n,(()=>{const A=500n*p23[2]-40n*p23[0]**2n;return A*A<425n**2n*p23[0]*p23[1]**2n})()];assert(negativeControls.every(Boolean),"invalid constants");
 const synthetic={momentPSD:5n*41n-100n>=0n&&41n*4n-81n>=0n&&5n*41n*4n-5n*81n-400n>=0n,localizerPSD:3n*39n*4n>=81n,sharpSeparate:30n*41n>=700n&&20n*41n<=1300n&&20n*81n<=9n*400n,jointGapNumerator:String(41n*1000n-425n*90n-78n*100n)};
 assert(synthetic.momentPSD&&synthetic.localizerPSD&&synthetic.sharpSeparate&&BigInt(synthetic.jointGapNumerator)<0n,"synthetic");
 const U_n=9649499849332599n,U_d=800000000000000n;const capGap=233n**2n*20n*U_d-9n*U_n*100n**2n;assert(capGap>0n,"skew coefficient");assert(13n*U_n===125443498041323787n,"quartic coefficient");
 const roots=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(const a of [-1n,1n])for(const b of [-1n,1n]){const z=Array(5).fill(0n);z[i]=a;z[j]=b;roots.push(z)}
 const choose=(n,k)=>{let z=1n;for(let i=0;i<k;i++)z=z*BigInt(n-i)/BigInt(i+1);return z};
 let pairChecks=0;for(let i=0;i<40;i++)for(let j=i+1;j<40;j++){assert(roots[i].reduce((s,x,k)=>s+x*roots[j][k],0n)<=1n,"D5");pairChecks++}
 const liftChecks=[];for(const n of [8,9,11]){
 const g=roots.slice(0,n).map(x=>roots.slice(0,n).map(y=>x.reduce((s,v,k)=>s+v*y[k],0n))),den=[1,2,3,4].map(r=>choose(n-r,4-r)),D=den.reduce((a,b)=>a*b,1n);
 for(const kind of ["p2","p3","p4","p22"]){const k=kind==="p2"?2:kind==="p3"?3:4;
 function terms(S,weighted){let total=0n;const a=[];function rec(){if(a.length===k){let v=1n;if(kind==="p22")v=g[a[0]][a[1]]**2n*g[a[2]][a[3]]**2n;else for(let i=0;i<k;i++)v*=g[a[i]][a[(i+1)%k]];total+=v*(weighted?D/den[new Set(a).size-1]:D);return}for(const i of S){a.push(i);rec();a.pop()}}rec();return total}
 const direct=terms(Array.from({length:n},(_,i)=>i),false);let lifted=0n;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)lifted+=terms([i,j,k,l],true);assert(direct===lifted,"lift");liftChecks.push({n,kind,scaledTotal:String(direct/D)})}}
 const Q4=425564444372791599n,Q22=122645949797336691n*10n;const l48={sharpLowerGapNumerator:String(30n*Q4-7n*Q22),sharpUpperGapNumerator:String(13n*Q22-20n*Q4),passes:true};assert(BigInt(l48.sharpLowerGapNumerator)>=0n&&BigInt(l48.sharpUpperGapNumerator)>=0n,"old L48 passes");
 return{integerSpectra:count,sharpUpperSpectrum:p14.map(String),sharpLowerSpectrum:p23.map(String),endpointChecks,negativeControls,synthetic,capGapInteger:String(capGap),l48,D5Pairs:pairChecks,liftChecks}
}
console.log(JSON.stringify(replay(),null,2));
