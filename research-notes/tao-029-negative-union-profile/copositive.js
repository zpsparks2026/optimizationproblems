'use strict';
function run(){
 const H=[1125n,1200n,1300n,1400n,1440n,1460n],D=1000n,L=2000n;
 const ass=(b,m)=>{if(!b)throw Error(m)};
 function cap(T,h,k){if(T===-D)return 0;const n=D*(D*(h*h+k*k)-2n*T*h*k),d=L*L*(D*D-T*T);if(2n*n<d)return 6;for(let m=4n;m>=1n;m--)if(2n*m*n<(m+1n)*d)return Number(m);return 0}
 function mean(T,h,k,a,b,c){let m=BigInt(a+b+c),x=BigInt(a)*h+BigInt(b+c)*k,y=BigInt(b)*h+BigInt(a+c)*k;return !m||2n*D*(D*(x*x+y*y)-2n*T*x*y)<m*(m+1n)*L*L*(D*D-T*T)}
 function cross(T,h,k){return 2n*D*(2n*D*h*k-T*(h*h+k*k))>=L*L*(D*D-T*T)}
 function upper(T,h,k,p){let q=p.map((n,i)=>[BigInt(n),i===0?h:k,i===1?h:k]).filter(x=>x[0]>0n).map(([n,h,k])=>[n,n*h,n*k]);return q.map(([n,x,y],i)=>q.map(([m,u,v],j)=>(n*m+(i===j?n:0n))*L*L*(D*D-T*T)-2n*D*(D*(x*u+y*v)-T*(x*v+y*u))))}
 function cop2(a,b,c){return a>=0n&&c>=0n&&(b>=0n||b*b<=a*c)}
 function cop(M){let n=M.length;if(!n)return true;for(let i=0;i<n;i++){if(M[i][i]<0n)return false;for(let j=i+1;j<n;j++)if(!cop2(M[i][i],M[i][j],M[j][j]))return false}
 if(n<3)return true;for(let i=0;i<3;i++){let [j,k]=[0,1,2].filter(v=>v!==i);if(M[i][j]<0n&&M[i][k]<0n){let a=M[i][i];ass(a>0n,'pair implies positive pivot');return cop2(a*M[j][j]-M[i][j]**2n,a*M[j][k]-M[i][j]*M[i][k],a*M[k][k]-M[i][k]**2n)}}return true}
 // Independently check rejected matrices by rational nonnegative witness.
 function witness(M){let n=M.length;for(let i=0;i<n;i++){if(M[i][i]<0n)return Array.from({length:n},(_,j)=>j===i?1n:0n);for(let j=i+1;j<n;j++)if(M[i][j]<0n&&M[i][j]**2n>M[i][i]*M[j][j]){let a=M[i][i],c=M[j][j],b=M[i][j];let w=Array(n).fill(0n);if(a>0n){w[i]=-b;w[j]=a}else {w[i]=c+1n;w[j]=-b}return w}}
 if(n===3)for(let i=0;i<3;i++){let [j,k]=[0,1,2].filter(v=>v!==i);if(M[i][j]<0n&&M[i][k]<0n){let a=M[i][i],b=M[i][j],c=M[i][k],A=a*M[j][j]-b*b,B=a*M[j][k]-b*c,C=a*M[k][k]-c*c;if(B<0n&&B*B>A*C){let y,z;if(A>0n){y=-B;z=A}else{y=C+1n;z=-B}let w=Array(3);w[i]=-b*y-c*z;w[j]=a*y;w[k]=a*z;return w}}}
 return null}
 function qf(M,w){return M.reduce((s,r,i)=>s+r.reduce((t,v,j)=>t+v*w[i]*w[j],0n),0n)}
 let removed=0,strict=0,checked=0,maxOld=0,examples=[],controls=0;for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++)for(let T=-999n;T<=500n;T++){
 let h=H[i],k=H[j],o=cap(T,h,h),s=cap(T,h,k),I=cap(T,k,k),R=cross(T,h,k)?4:6,table=new Map();for(let a=0;a<=o;a++)for(let b=0;b<=o-a;b++)for(let c=0;c<=o-a-b;c++)if(a+c<=s&&b+c<=s&&c<=I&&a+b+c<=R)table.set(`${a},${b},${c}`,mean(T,h,k,a,b,c));
 let old=0,now=0;for(let [key,v] of table){if(!v)continue;let [a,b,c]=key.split(',').map(Number),valid=true;for(let x=0;x<=a;x++)for(let y=0;y<=b;y++)for(let z=0;z<=c;z++)if(!table.get(`${x},${y},${z}`))valid=false;if(!valid)continue;
 let p=[a,b,c],m=a+b+c,M=upper(T,h,k,p),ok=cop(M);checked++;old=Math.max(old,m);if(ok){now=Math.max(now,m)}else{removed++;let w=witness(M);ass(w&&w.every(v=>v>=0n)&&qf(M,w)<0n,'negative witness');if(examples.length<4)examples.push({h:String(h),k:String(k),T:String(T),p,M:M.map(r=>r.map(String)),w:w.map(String),q:String(qf(M,w))})}
 // Same-type profiles passing mean must pass the 1x1 test.
 if([a,b,c].filter(v=>v>0).length<=1){ass(ok,'same-type control');controls++}
 }
 if(now<old){strict++;maxOld=Math.max(maxOld,old-now)}
 }
 // Hand-created controls including a matrix where pair tests pass but full matrix fails.
 let M=[[3n,-2n,-2n],[-2n,3n,-2n],[-2n,-2n,3n]];ass(!cop(M)&&qf(M,witness(M))<0n,'three-way negative');ass(cop([[1n,-1n,1n],[-1n,1n,-1n],[1n,-1n,1n]]),'rank-one PSD equality');
 return {checked,removed,strict,maxDrop:maxOld,controls,examples}
}
console.log(JSON.stringify(run(),null,2));
