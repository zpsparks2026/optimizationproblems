'use strict';
function audit(){
 const H=[1125n,1200n,1300n,1400n,1440n,1460n],D=1000n,L=2000n;
 const assert=(b,msg)=>{if(!b)throw Error(msg)};
 function cap(T,h,k){if(T===-D)return 0;const n=D*(D*(h*h+k*k)-2n*T*h*k),d=L*L*(D*D-T*T);if(2n*n<d)return 6;for(let m=4n;m>=1n;m--)if(2n*m*n<(m+1n)*d)return Number(m);return 0}
 function mean(T,h,k,a,b,c,alt=false){let m=BigInt(a+b+c),x=BigInt(a)*h+BigInt(b+c)*k,y=BigInt(b)*h+BigInt(a+c)*k;if(!m)return true;let rhs=m*(m+1n)*L*L*(D*D-T*T);let lhs=alt?D*((x+y)**2n*(D-T)+(x-y)**2n*(D+T)):2n*D*(D*(x*x+y*y)-2n*T*x*y);return lhs<rhs}
 function crossStrict(T,h,k){return 2n*D*(2n*D*h*k-T*(h*h+k*k))>=L*L*(D*D-T*T)}
 function profile(T,h,k){if(T===-D)return {old:0,refined:0,profiles:[[0,0,0]],parity:0};let old=cap(T,h,h),single=cap(T,h,k),inter=cap(T,k,k),rank=crossStrict(T,h,k)?4:6;
 let table=new Map(),profiles=[],parity=0;for(let a=0;a<=old;a++)for(let b=0;b<=old-a;b++)for(let c=0;c<=old-a-b;c++){
 let m=a+b+c;if(a+c>single||b+c>single||c>inter||m>rank)continue;
 let x=mean(T,h,k,a,b,c),y=mean(T,h,k,a,b,c,true);assert(x===y,'sum-difference identity');table.set(`${a},${b},${c}`,x);
 if(c===0&&x)parity=Math.max(parity,m);
 }
 for(let [key,ok] of table){if(!ok)continue;let [a,b,c]=key.split(',').map(Number),valid=true;for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)for(let k0=0;k0<=c;k0++)if(!table.get(`${i},${j},${k0}`))valid=false;if(valid)profiles.push([a,b,c])}
 let refined=Math.max(...profiles.map(p=>p.reduce((a,b)=>a+b,0)));return {old,refined,profiles,parity}}
 let comparisons=0,strict=0,rankGain=0,zero=0,delta=0,profiles=0,byPair=[],example=null,subsetGain=0,nonempty=0,dropHist={};for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++){
 let s=0,tot=0,max=0,ex=null;for(let T=-D;T<=D/2n;T++){
 let v=profile(T,H[i],H[j]);comparisons++;profiles+=v.profiles.length;
 assert(v.refined<=v.old,'not a relaxation');assert(v.refined<=v.parity,'subset comparison');
 if(v.refined<v.parity)subsetGain++;
 if(v.old>0)nonempty++;
 if(v.refined<v.old){strict++;s++;delta+=v.old-v.refined;max=Math.max(max,v.old-v.refined);dropHist[v.old-v.refined]=(dropHist[v.old-v.refined]||0)+1;if(v.refined===0)zero++;if(!ex||v.old-v.refined>ex.old-ex.refined)ex={t:String(T),old:v.old,refined:v.refined};if(!example&&v.refined>=2&&v.old-v.refined>=2)example={h:String(H[i]),k:String(H[j]),t:String(T),old:v.old,refined:v.refined,profiles:v.profiles};}
 if(T!==-D&&crossStrict(T,H[i],H[j])&&v.old===6)rankGain++;
 tot++}
 byPair.push({h:String(H[i]),k:String(H[j]),strict:s,total:tot,maxDrop:max,example:ex})}
 // Exact attainable same-type simplex / orthoplex controls: heights move up 1/2000; use original weak cap at increased heights by direct comparisons.
 let controls=0;for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++)for(let T=-990n;T<=500n;T+=10n){
 let h=H[i]+1n,k=H[j]+1n,n=D*(D*(h*h+k*k)-2n*T*h*k),d=L*L*(D*D-T*T),m=0;if(2n*n<=d)m=6;else for(let a=4n;a>=1n;a--)if(2n*a*n<=(a+1n)*d){m=Number(a);break}
 let v=profile(T,H[i],H[j]);assert(v.profiles.some(p=>p[0]===m&&p[1]===0&&p[2]===0),'attainable same-type profile excluded');controls++}
 // Explicit physical two-neighbor control at t=0.5, h=.5625, k=.73; heights .563,.731 swapped, neighbor inner product .5.
 // Gram residual has eigenvalues 1.5-(a+b)^2/(1+t), .5-(a-b)^2/(1-t), both >0.
 let a=1126n,b=1462n,T=500n;assert(3n*L*L*(D+T)>2n*D*(a+b)**2n&&L*L*(D-T)>2n*D*(a-b)**2n,'physical Gram');let v=profile(T,1125n,1460n);assert(v.profiles.some(p=>p[0]===1&&p[1]===1&&p[2]===0),'mixed physical control');
 return {comparisons,nonempty,strict,zero,delta,rankGain,subsetGain,profiles,dropHist,byPair,example,controls,mixedControl:{t:'1/2',h:'9/16',k:'73/100',actualHeights:['563/1000','731/1000'],old:v.old,refined:v.refined}}
}
console.log(JSON.stringify(audit(),null,2));
