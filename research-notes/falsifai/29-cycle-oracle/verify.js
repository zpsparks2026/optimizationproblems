"use strict";
console.log(JSON.stringify((function verify(){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], C=[[0,1,2,3],[0,2,1,3],[0,3,1,2]], sgn=x=>x>0n?1:x<0n?-1:0;
 const sign1=(p,q,r)=>{let a=sgn(p),b=r===0n?0:sgn(q);return !a?b:!b||a===b?a:a*sgn(p*p-q*q*r)};
 const sign2=(p,s,r,t,u)=>{let a=sign1(p,s,r),b=u===0n?0:sgn(t);return !a?b:!b||a===b?a:a*sign1(p*p+s*s*r-t*t*u,2n*p*s,r)};
 const cmp=(a,b)=>sign2(a[0]-b[0],a[1],a[2],-b[1],b[2]);
 function path([l,u],[v,w],D){const Q=D*D,ep=(a,b,s)=>[a*b,s,(Q-a*a)*(Q-b*b)];return [l+v<=0n&&u+w>=0n?[-Q,0n,0n]:l+v>0n?ep(l,v,-1n):ep(u,w,-1n),l<=w&&v<=u?[Q,0n,0n]:u<v?ep(u,v,1n):ep(l,w,1n)]}
 function cycle(B,D){const get=(i,j)=>B[E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j))];return C.every(([a,c,b,d])=>{const [l,u]=path(get(a,b),get(b,c),D),[v,w]=path(get(a,d),get(d,c),D);return cmp(l,w)<=0&&cmp(v,u)<=0})}
 function det(A){A=A.map(r=>r.slice());let n=A.length,sg=1n,prev=1n;if(!n)return 1n;for(let j=0;j<n-1;j++){let k=j;while(k<n&&A[k][j]===0n)k++;if(k===n)return 0n;if(k!==j){[A[j],A[k]]=[A[k],A[j]];sg=-sg}let p=A[j][j];for(let i=j+1;i<n;i++){for(let h=j+1;h<n;h++)A[i][h]=(A[i][h]*p-A[i][j]*A[j][h])/prev;A[i][j]=0n}prev=p}return sg*A[n-1][n-1]}
 const replace=(A,j)=>A.map((r,i)=>r.map((x,k)=>k===j?(i===A.length-1?1n:0n):x));
 function rank1(B,D){for(let mask=0;mask<8;mask++){const s=[1,...[0,1,2].map(i=>mask&(1<<i)?-1:1)],M=Array.from({length:4},()=>Array(4).fill(D));E.forEach(([i,j],k)=>M[i][j]=M[j][i]=s[i]===s[j]?B[k][1]:-B[k][0]);for(let f=1;f<16;f++){const ix=[0,1,2,3].filter(i=>f&(1<<i)),k=ix.length;if(k===1)continue;const A=ix.map(i=>[...ix.map(j=>M[i][j]),-1n]);A.push([...ix.map(()=>1n),0n]);const den=det(A);if(!den||det(replace(A,k))*den>=0n)continue;if(ix.every((_,i)=>det(replace(A,i))*den>=0n))return false}}return true}
 function feasible(B,D){if(D<=0n||B.length!==6||B.some(([l,u])=>l<-D||l>u||u>D))throw Error("invalid interval");return cycle(B,D)&&rank1(B,D)}
 function pointPSD(v,D){const M=Array.from({length:4},()=>Array(4).fill(D));E.forEach(([i,j],k)=>M[i][j]=M[j][i]=v[k]);for(let f=1;f<16;f++){const ix=[0,1,2,3].filter(i=>f&(1<<i));if(det(ix.map(i=>ix.map(j=>M[i][j])))<0n)return false}return true}
 const assert=(v,m)=>{if(!v)throw Error(m)};
 let signs=0;for(let p=-4n;p<=4n;p++)for(let s=-1n;s<=1n;s++)for(let t=-1n;t<=1n;t++)for(let a=0n;a<=4n;a++)for(let b=0n;b<=4n;b++){assert(sign2(p,s,a*a,t,b*b)===sgn(p+s*a+t*b),"radical signs");signs++}
 const syn=[[-10,5],[-8,-8],[-8,-8],[-8,-8],[5,5],[-10,5]].map(r=>r.map(BigInt));assert(rank1(syn,10n)&&!cycle(syn,10n),"rank-two control");const neg=Array.from({length:6},()=>[-2n,-2n]);assert(cycle(neg,5n)&&!rank1(neg,5n),"rank-one control");
 let points=0,cycles=0,pass=0;for(let n=0;n<4096;n++){let v=Array.from({length:6},(_,k)=>BigInt((n>>(2*k))&3)-2n),B=v.map(x=>[x,x]),ok=pointPSD(v,2n),c=cycle(B,2n);assert(feasible(B,2n)===ok,"singleton mismatch "+n);points++;if(!c)cycles++;if(ok)pass++}
 assert(feasible(Array.from({length:6},()=>[0n,0n]),1n),"identity");
 return {signs,points,cycle_rejected:cycles,psd_points:pass,rank_two_only_control:true,rank_one_only_control:true,identity:true}
})(), null, 2));
