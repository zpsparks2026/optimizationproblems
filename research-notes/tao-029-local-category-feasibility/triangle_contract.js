'use strict';
// Outward exact projection; any actual PSD Gram in the input is retained.
function contract(D,box,maxPasses=8){
 const ck=(x,s)=>{if(!x)throw Error(s)},T=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]];
 ck(Number.isSafeInteger(D)&&D>0&&D<=1000000000&&Number.isSafeInteger(maxPasses)&&maxPasses>=1&&maxPasses<=32,"triangle contraction budget");
 ck(Array.isArray(box)&&box.length===6&&box.every(x=>Array.isArray(x)&&x.length===2&&x.every(Number.isSafeInteger)&&x[0]>=-D&&x[0]<=x[1]&&x[1]<=D),"triangle contraction box");
 let B=box.map(x=>x.slice()),d=BigInt(D),d2=d*d,steps=0,checks=0;
 function sqrtCeil(n){ck(n>=0n,"negative radicand");if(n===0n)return 0n;let r=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let s=(r+n/r)>>1n;if(s>=r)break;r=s}let a=r*r===n?r:r+1n;ck(a*a>=n&&(a===0n||(a-1n)*(a-1n)<n),"exact sqrt");return a}
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 function cap(x,y,lo){x=BigInt(x);y=BigInt(y);let p=x*y,R=(d2-x*x)*(d2-y*y),r=sqrtCeil(R),m=lo?floor(p-r,d):ceil(p+r,d),s=lo?p-d*m:d*m-p;ck(s>=0n&&s*s>=R&&m>=-d&&m<=d,"outward rounded bound");return Number(m)}
 function project(a,b){let l=-D,h=D;if(a[0]+b[0]>0)l=cap(a[0],b[0],true);else if(a[1]+b[1]<0)l=cap(a[1],b[1],true);if(a[0]>b[1])h=cap(a[0],b[1],false);else if(b[0]>a[1])h=cap(a[1],b[0],false);return [l,h]}
 for(let pass=1;pass<=maxPasses;pass++){let n=0;for(let t of T)for(let i=0;i<3;i++){let x=t[i],y=t[(i+1)%3],z=t[(i+2)%3],v=project(B[y],B[z]),a=B[x],b=[Math.max(a[0],v[0]),Math.min(a[1],v[1])];checks++;if(b[0]!==a[0]||b[1]!==a[1]){n++;steps++;B[x]=b;if(b[0]>b[1])return {empty:true,box:B,steps,checks,pass,stable:false}}}if(!n)return {empty:false,box:B,steps,checks,pass,stable:true}}
 return {empty:false,box:B,steps,checks,pass:maxPasses,stable:false};
}
module.exports={contract};
