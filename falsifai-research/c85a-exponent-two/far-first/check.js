"use strict";
function run(){
let counts={geometry:0,log_margins:0,segment:0,scalar:0,c030:0,negative:0,chord_diagnostic:0};const ck=(k,b)=>{if(!b)throw Error(k+" failed "+JSON.stringify(counts));counts[k]++};
for(let K=2;K<=100;K++){
 const N=128*K+1,F=[16*K,20*K],near=(a,j)=> (j%2?-1:1)*(a===0?2*Math.ceil(j/2):2*Math.ceil(j/2)-1);
 const arms=F.map((f,a)=>[f,...Array.from({length:K-1},(_,i)=>near(a,i+1))]);
 const all=[0,...arms.flat()];ck("geometry",new Set(all).size===2*K+1);ck("geometry",32*K<N);ck("geometry",4*16*K*129>=64*N);
 for(let x of all)for(let y of all){ck("geometry",2*Math.abs(x-y)<N);if(x!==y)ck("geometry",Math.abs(x-y)>=1);}
 for(let a=0;a<2;a++)for(let j=1;j<=K;j++){
   let pref=arms[a].slice(0,j),ns=pref.slice(1),b=ns.filter(x=>x<0).length,m=ns.filter(x=>x>0).length;
   ck("geometry",b===m||b===m+1);ck("log_margins",2*(m+1)<=2*K);
   for(let k=1;k<=m;k++){ck("log_margins",4*K<=F[a]-K);ck("log_margins",2*k<=K+1);if(a===1)ck("log_margins",2*k+1<=2*K);}
   for(let x of ns){ck("geometry",F[a]-x>=Math.abs(x));ck("geometry",8*Math.abs(x)<=N);}
   if(K<=40){let nodes=[0,...pref];const logP=x=>nodes.filter(y=>y!==x).reduce((s,y)=>s+Math.log(2*Math.sin(Math.PI*Math.abs(x-y)/N)),0);let pc=logP(0);for(let x of pref)ck("chord_diagnostic",logP(x)>=pc-1e-10);}
 }
 if(K<=24)for(let a=0;a<2;a++)for(let root of all){
  const ar=[0,...arms[a]];
  for(let start=0;start<K;start++){
   if(start!==0&&ar[start]!==root)continue;
   let bad=0;
   for(let end=start+1;end<=K;end++){
    let x=ar[end];if(x===root)break;
    const l=end-start,firstFar=start===0&&end===1,rootFar=F.includes(root);
    if(root!==0&&!rootFar&&!firstFar&&Math.sign(x)===Math.sign(root))bad++;
    ck("segment",bad<=Math.floor(l/2));
    if(firstFar&&root!==0){ck("segment",Math.abs(x)<=5*Math.abs(x-root));}
    else if(root===0||rootFar||Math.sign(x)!==Math.sign(root)){ck("segment",Math.abs(x)<=Math.abs(x-root));}
   }
  }
 }
 ck("scalar",400*2500<=1000000);
 ck("scalar",16*16*65<130*130);
 ck("scalar",132<130000);ck("scalar",6*130<10000);
 ck("negative",F[0]-2<F[0]&&F[0]-2>0);
}
for(let n=3;n<=500;n++){
 let d=4*n;
 for(let i=2;i<=n;i++){let a=2*n+i,c=d-a;let v=a*a+c*c+(i<n?a*(c-1):0)+(i>2?(a-1)*c:0);ck("c030",v<=d*(d-1));}
 ck("c030",16*4096+8*2112<32*4096);ck("c030",8*130<4096);ck("c030",49152*n*n+258*n<=50000*n*n);
}
return counts;
}
const results=run(); if(typeof module!=="undefined")module.exports=results;if(typeof console!=="undefined")console.log(JSON.stringify(results,null,2));
