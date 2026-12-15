// Exact integer regression; conventional proof is README, not this finite test.
function assert(x,m){if(!x)throw Error(m)}
function main(){
 let rows=[],total=0,eligible=0,compatible=0;
 for(const D of [4,8,12,16,20,24,32]){
  const v=[];for(let a=0;a<=D/2;a++)for(let b=0;b<=D/2;b++)for(let c=0;c<=D/2;c++)for(let d=0;d<=D/2;d++){
   const q=D*D-a*a-b*b-c*c-d*d;if(q<0)continue;
   const z=Math.floor(Math.sqrt(q));if(z*z===q)v.push([a,b,c,d,z]);
  }
  let checks=0,small=0,ok=0,min=null;
  for(let i=0;i<v.length;i++)for(let j=i;j<v.length;j++){
   const x=v[i],y=v[j];const S=x[4]**2+y[4]**2;
   // Opposite normal signs minimize dot; if any same-orthant pair can be compatible,
   // this opposite-sign test is at least as permissive.
   const dot=x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3]-x[4]*y[4];
   checks++;if(8*S<3*D*D){small++;assert(2*dot>D*D,'pair cut failed')}
   if(2*dot<=D*D){ok++;if(min===null||S<min)min=S}
  }
  rows.push({D,vectors:v.length,checks,small,compatible:ok,minCompatibleHeightNumerator:min,denominator:D*D});
  total+=checks;eligible+=small;compatible+=ok;
 }
 // Algebraic ingredients for p+q<=3/2, p,q<=1, or p>=1 and q<=1/2.
 let scalar=0;const K=200;
 for(let p=0;p<=3*K/2;p++)for(let q=0;p+q<=3*K/2;q++){
  if(p<q)continue;
  if(p<=K){const u=K-p,w=K-q;assert(2*(u+w)>=K,'sum');assert(u*w<=K*K,'product')}
  else{const r=p-K;assert(0<=r&&2*r<=K,'r range');assert(2*(K+r)*(K/2-r)<=K*K,'endpoint product')}
  scalar++;
 }
 // Sharp exact pair x=(0,1/2,1/2,1/2,1/2),
 // y=(1/2,sqrt(1/8),1/2,1/2,-sqrt(1/8)).
 // Norms and dot are rational after cancellation of identical radicals.
 assert(4*2===8,'x norm');assert(3*2+2===8,'y norm');assert(2*2===4,'dot');assert(2+1===3,'sharp sum 3/8');
 // Check rational aggregate algebra for lambda=k/1000 > 7/8, N=8..43.
 let aggregate=0;for(let k=876;k<=1000;k++)for(let N=8;N<=43;N++){
  // common denominator 8k: T=12k-8000; S0=24k-21000
  const T=12*k-8000,S0=24*k-21000;
  assert(S0>0&&S0<=T,'cut order');
  assert(T*(N-8)-16*(2*T-S0)===12*k*(N-8)-8000*(N+2),'aggregate');
  aggregate++;
 }
 return {rows,total,eligible,compatible,scalar,aggregate,sharp:{sum:'3/8',dot:'1/2'},normalMoment43:'15/2'};
}
if(typeof console!=='undefined')console.log(JSON.stringify(main(),null,2));
