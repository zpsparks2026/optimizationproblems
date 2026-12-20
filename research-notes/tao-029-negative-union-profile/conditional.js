'use strict';
function audit(){
 const H=[1125n,1200n,1300n,1400n,1440n,1460n],D=1000n,L=2000n;
 function cap(T,h,k){if(T===-D)return 0;const n=D*(D*(h*h+k*k)-2n*T*h*k),d=L*L*(D*D-T*T);if(2n*n<d)return 6;for(let m=4n;m>=1n;m--)if(2n*m*n<(m+1n)*d)return Number(m);return 0}
 function mean(T,h,k,a,b,c){let m=BigInt(a+b+c),x=BigInt(a)*h+BigInt(b+c)*k,y=BigInt(b)*h+BigInt(a+c)*k;return !m||2n*D*(D*(x*x+y*y)-2n*T*x*y)<m*(m+1n)*L*L*(D*D-T*T)}
 function cross(T,h,k){return 2n*D*(2n*D*h*k-T*(h*h+k*k))>=L*L*(D*D-T*T)}
 function cop2(a,b,c){return a>=0n&&c>=0n&&(b>=0n||b*b<=a*c)}
 function cop(M){let n=M.length;if(!n)return true;for(let i=0;i<n;i++){if(M[i][i]<0n)return false;for(let j=i+1;j<n;j++)if(!cop2(M[i][i],M[i][j],M[j][j]))return false}if(n<3)return true;for(let i=0;i<3;i++){let [j,k]=[0,1,2].filter(v=>v!==i);if(M[i][j]<0n&&M[i][k]<0n){let a=M[i][i];return cop2(a*M[j][j]-M[i][j]**2n,a*M[j][k]-M[i][j]*M[i][k],a*M[k][k]-M[i][k]**2n)}}return true}
 function upper(T,h,k,p){let q=p.map((n,i)=>[BigInt(n),i===0?h:k,i===1?h:k]).filter(x=>x[0]>0n).map(([n,h,k])=>[n,n*h,n*k]);return q.map(([n,x,y],i)=>q.map(([m,u,v],j)=>(n*m+(i===j?n:0n))*L*L*(D*D-T*T)-2n*D*(D*(x*u+y*v)-T*(x*v+y*u))))}
 function profiles(T,h,k){let old=cap(T,h,h),single=cap(T,h,k),inter=cap(T,k,k),rank=cross(T,h,k)?4:6,table=new Map(),P=[];for(let a=0;a<=old;a++)for(let b=0;b<=old-a;b++)for(let c=0;c<=old-a-b;c++)if(a+c<=single&&b+c<=single&&c<=inter&&a+b+c<=rank)table.set(`${a},${b},${c}`,mean(T,h,k,a,b,c));
 for(let [key,v] of table){if(!v)continue;let [a,b,c]=key.split(',').map(Number),valid=true;for(let x=0;x<=a;x++)for(let y=0;y<=b;y++)for(let z=0;z<=c;z++)if(!table.get(`${x},${y},${z}`)||!cop(upper(T,h,k,[x,y,z])))valid=false;if(valid)P.push([a,b,c])}return P}
 let strictI=0,strictB=0,strictOnly=0,nonempty=0,strictTotal=0,examples={},checked=0;for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++)for(let T=-999n;T<=500n;T++){
 let h=H[i],k=H[j],P=profiles(T,h,k),old=cap(T,h,h),single=cap(T,h,k),M=Math.max(...P.map(([a,b,c])=>a+b+c));checked++;if(M<old)strictTotal++;if(M===0)continue;nonempty++;
 let I=P.filter(([a,b,c])=>c>0),A=P.filter(([a,b,c])=>a+c>0),O=P.filter(([a,b,c])=>a>0);
 let MI=Math.max(0,...I.map(([a,b,c])=>a+b+c)),MB=Math.max(0,...A.map(([a,b,c])=>b+c)),MO=Math.max(0,...O.map(([a,b,c])=>a+b+c));
 if(I.length&&MI<M){strictI++;examples.I??={h:String(h),k:String(k),t:String(T),M,MI,P}}
 if(A.length&&MB<single){strictB++;examples.B??={h:String(h),k:String(k),t:String(T),single,MB,P}}
 if(O.length&&MO<M){strictOnly++;examples.O??={h:String(h),k:String(k),t:String(T),M,MO,P}}
 }
 return {checked,nonempty,strictTotal,strictI,strictB,strictOnly,examples}
}
console.log(JSON.stringify(audit(),null,2));
