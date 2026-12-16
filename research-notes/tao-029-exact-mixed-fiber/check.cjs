function check(){
 const N=2000n,abs=x=>x<0n?-x:x;
 function perms(xs){if(!xs.length)return [[]];return xs.flatMap((x,i)=>perms(xs.filter((_,j)=>i!==j)).map(t=>[x,...t]))}
 const ps=[[],...[1,2,3,4].map(k=>perms(Array.from({length:k},(_,i)=>i)).map(p=>[p,(-1n)**BigInt(p.reduce((s,v,i)=>s+p.slice(i+1).filter(w=>w<v).length,0))]))];
 function det(m){return ps[m.length].reduce((s,[p,sign])=>s+sign*p.reduce((v,j,i)=>v*m[i][j],1n),0n)}
 function matrix(a,b,c,e,A,B,C,D){return [[a,0n,A,B],[0n,b,C,D],[A,C,c,0n],[B,D,0n,e]]}
 function dots(A,B,C,D){return [A+B+C+D,A-B+C-D,A+B-C-D,A-B-C+D].every(z=>2n*z<=N)}
 function physical(a,b,c,e,A,B,C,D){if(!dots(A,B,C,D))return false;let m=matrix(a,b,c,e,A,B,C,D);for(let mask=1;mask<16;mask++){let ix=[0,1,2,3].filter(i=>mask&(1<<i));if(det(ix.map(i=>ix.map(j=>m[i][j])))<0n)return false}return true}
 function interval(a,b,c,e,A,B,C,D){let H=a*e-B*B;if(H<0n||b*e<D*D||!dots(A,B,C,D))return false;if(H===0n)return A===0n&&B*D===0n&&e*C*C<=c*(b*e-D*D);let U=c*H-e*A*A,V=b*H-a*D*D;return U>=0n&&V>=0n&&(H*C+A*B*D)**2n<=U*V}
 function face(a,b,c,e,A,B,C,D){if(C!==-B)return false;let P=a*c-A*A,Q=b*e-D*D,s=B*B;if(P<0n||Q<=0n)return false;if(P===0n)return s===0n;let f=P*b-s*a,g=P*e-s*c,h=P*D-s*A;return f>=0n&&g>=0n&&f*g>=h*h}
 let seed=29121619;function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt(seed%n)}
 let out={general:0,physical:0,singular:0,singularPhysical:0,face:0,facePhysical:0,detIdentity:0,sharp:0,priorGap:0};
 function assert(t){if(!t)throw Error("failed")}
 for(let i=0;i<18000;i++){let a=rand(131),c=rand(131),b=N-a,e=N-c,A=rand(301)-150n,B=rand(1101)-550n,C=rand(1101)-550n,D=rand(2301)-1150n,p=physical(a,b,c,e,A,B,C,D);assert(p===interval(a,b,c,e,A,B,C,D));out.general++;out.physical+=Number(p)}
 for(let [a,c,B] of [[0n,0n,0n],[0n,100n,0n],[80n,0n,400n],[125n,0n,500n]]){let b=N-a,e=N-c;for(let C=-500n;C<=500n;C+=50n)for(let D of [-1000n,-500n,0n,500n,1000n]){let p=physical(a,b,c,e,0n,B,C,D);assert(p===interval(a,b,c,e,0n,B,C,D));out.singular++;out.singularPhysical+=Number(p)}}
 for(let i=0;i<10000;i++){let a=rand(131),c=rand(131),b=N-a,e=N-c,A=rand(281)-140n,D=N/2n-A,B=rand(1101)-550n,C=rand(4)===0n?rand(1101)-550n:-B,p=physical(a,b,c,e,A,B,C,D);assert(p===face(a,b,c,e,A,B,C,D));out.face++;out.facePhysical+=Number(p);if(C===-B){let P=a*c-A*A,Q=b*e-D*D,s=B*B,T=a*e+b*c-2n*A*D;assert(det(matrix(a,b,c,e,A,B,C,D))===s*s-T*s+P*Q);out.detIdentity++}}
 let a=100n,c=a,b=1900n,e=b,A=0n,D=1000n,B=300n,C=-B;assert(physical(a,b,c,e,A,B,C,D)&&!physical(a,b,c,e,A,B+1n,-B-1n,D));assert(B*B===a*(b-D));out.sharp++;assert(2n*B*B*(b*e)<2n*a*e*(b*e-D*D));out.priorGap++;
 return out;
}
console.log(JSON.stringify(check(),null,2));
