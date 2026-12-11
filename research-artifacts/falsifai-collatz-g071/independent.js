function independent(){
 const ck=(x,m)=>{if(!x)throw Error(m)},bit=x=>x.toString(2).length,gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a};
 let d=1n,covered=5120,steps=0,lastK=0;
 for(let k=1;k<=10000;k++){
   if(k===1){for(let j=2n;j<=5n;j++)d=d/gcd(d,j)*j}else{for(let j=BigInt(2*k+2);j<=BigInt(2*k+3);j++)d=d/gcd(d,j)*j}
   let A=40320000n*d*16206n**BigInt(k),B=1540n*d,U=125n**BigInt(k);
   // Cover successive dyadic heights via endpoint comparisons, not derived bit width.
   if(A**4n>=1n<<BigInt(17*covered))continue;
   while((B<<BigInt(covered+1))<=U&&covered<40000){ck(A**4n<1n<<BigInt(17*covered),"size "+covered);covered++;steps++;lastK=k}
   if(covered===40000)break;
 }
 ck(covered===40000,"coverage");
 const S=1n<<14000n;
 function log(a,b){a=BigInt(a);b=BigInt(b);const p=a-b,q=a+b;let pn=p,qn=q,L=0n,U=0n;for(let j=1n;j<50000n;j+=2n){let den=qn*j,n=2n*S*pn,lo=n/den;if(lo===0n)return [L,U+2n];L+=lo;U+=(n+den-1n)/den;pn*=p*p;qn*=q*q}throw Error("tail")}
 const l2=log(2,1),l32=log(3,2),l3=[l2[0]+l32[0],l2[1]+l32[1]],lb=log(123,100);
 let A=l3[1],B=l2[0],pm=0n,pn=1n,qm=1n,qn=0n,cf=[];
 while(B>0n){let k=A/B,p=k*pn+pm,q=k*qn+qm,dl=p*l2[0]-q*l3[1],du=p*l2[1]-q*l3[0],sign=dl>0n?1:du<0n?-1:0;if(!sign)break;cf.push({p,q,sign,delta:sign===1?dl:-du});[A,B]=[B,A-k*B];[pm,pn]=[pn,p];[qm,qn]=[qn,q];if(bit(q)>6600)break}
 let last=2n,den=0,ups=[];for(let i=0;i+1<cf.length;i++){let x=cf[i],y=cf[i+1];ck(x.sign===-y.sign,"sign");let u=x.sign===1?x:y,l=x.sign===-1?x:y;ck(u.p*l.q-l.p*u.q===1n,"det");ups.push(u);if(x.q<2n||last>=2n**5120n)continue;ck(x.q===last&&y.q>x.q&&x.q**17n>(2n*y.q)**4n&&x.delta**4n*x.q**17n>(2n*l2[1])**4n,"den");last=y.q;den++}ck(last>=2n**5120n,"den cover");ups.sort((a,b)=>a.q<b.q?-1:a.q>b.q?1:0);
 const Q=24727,P=15601,c=4660,N=32768;const W=BigInt(Q)*(lb[1]+(S+10n**12n-1n)/(10n**12n)+BigInt(Q)*l2[1]-BigInt(P)*l3[0]);ck(W<BigInt(c)*l3[0]&&W>=BigInt(c-1)*l3[0],"width");
 function cap(q){let d=new Int32Array(Q+1);function add(a,b){d[a]++;d[b+1]--}for(let i=0;i<q;i++){let r=P*i%Q,lo=r-c+1;if(lo<0){add(0,r);add(lo+Q,Q-1)}else add(lo,r)}let m=0,s=0;for(let i=0;i<Q;i++){s+=d[i];m=Math.max(m,s)}return m}
 let caps=[Q,1054,485,84,19,8,3,2,1].map(q=>[q,cap(q)]),E=0;for(let r=0;r<Q;r++){let s=r,v=0;for(let[q,z]of caps){v+=Math.floor(s/q)*z;s%=q}E=Math.max(E,Q*v-c*r)}ck(E===315117,"rem");
 // Grouped finite proof using binary search for upper denominator and monotone cap.
 let bands=0,minSlack=1e9,prev=0,Cs=[];for(let n=68;n<N;n++){let M=n<512?cap(n+1):Math.floor((c*(n+1)+Q*13)/Q);ck(M>=prev,"monotonic");prev=M;Cs.push(BigInt(6*(2*n+3))<<BigInt(M))}
 let j=0,n=68;
 while(n<N){let C=Cs[n-68];while(j<ups.length&&ups[j].q<=C)j++;ck(j<ups.length,"upper");let F=ups[j].q,lo=n,hi=n;while(hi+1<N&&Cs[hi+1-68]<F&&Cs[hi+1-68]*F<=1n<<BigInt(lo))hi++;ck(Cs[hi-68]<F&&Cs[hi-68]*F<=1n<<BigInt(lo),"band");minSlack=Math.min(minSlack,lo-bit(Cs[hi-68]*F)+1);bands++;n=hi+1}
 return {scope:"second same-actor exact implementation; no native observation",dyadicHeights:steps,lastK,denominatorBands:den,rem:E,finiteGroupedBands:bands,minSlack,covered};
}
console.log(JSON.stringify(independent(),null,2));
