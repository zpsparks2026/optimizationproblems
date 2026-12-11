function audit(){
 const check=(x,msg)=>{if(!x)throw Error(msg)},bit=x=>x.toString(2).length,S=1n<<16384n,ceil=(a,b)=>(a+b-1n)/b;
 function log(a,b){a=BigInt(a);b=BigInt(b);const p=a-b,q=a+b,zl=S*p*p/(q*q),zu=ceil(S*p*p,q*q);let lo=S*p/q,hi=ceil(S*p,q),L=0n,U=0n;for(let j=1n;j<100000n;j+=2n){if(hi<=2n)return [L,U+4n];L+=2n*lo/j;U+=ceil(2n*hi,j);lo=lo*zl/S;hi=ceil(hi*zu,S)}throw Error("log tail")}
 const l2=log(2,1),l3=log(3,1),lb=log(123,100);
 check(73122192n<8103n*9025n,"Cauchy bound");
 check(142620n**2n<1009n**2n*20000n,"RS sqrt"); // all scaled by 1e5
 check(1481n*l2[0]>1026330n*S/1000n,"ln2 coefficient"); // 1.481 ln2 >1.02633; scaled by 1000
 check(125n**1000n>2n**6965n&&16206n**1000n<2n**13985n,"tail bases");
 check(1540n<2n**11n&&40320000n<2n**26n,"tail prefactors");
 const slope=17n*4003n-4n*16947n,intercept=4n*(30443n*4003n+16947n*(17000n+4n*4003n)),margin=slope*40000n*1000n-intercept;
 check(slope>0n&&margin>0n,"tail size");
 check(9999n*4003n<=40017n*1000n+4n*4003n,"tail k ceiling");
 // exact prime-power sieve; d=LCM(1..2k+3). For h dyadic height, verify A^4<2^(17h) and 1540*d*2^(h+1)<=125^k.
 const maxK=10020,primePower=new Int32Array(2*maxK+4),comp=new Uint8Array(primePower.length);
 for(let p=2;p<primePower.length;p++){if(comp[p])continue;for(let j=2*p;j<comp.length;j+=p)comp[j]=1;for(let j=p;j<comp.length;j*=p)primePower[j]=p}
 let d=1n,a=1n,b=1n,lastN=1,hnext=5120,used=0,minWidth=1e9,first=null,lastBand=null;
 for(let k=1;k<=maxK;k++){for(let j=lastN+1;j<=2*k+3;j++)if(primePower[j])d*=BigInt(primePower[j]);lastN=2*k+3;a*=125n;b*=16206n;
 let lo=Math.ceil(bit((40320000n*d*b)**4n)/17),ratio=a/(1540n*d),hi=ratio>0n?bit(ratio)-2:-1;
 if(lo<=hnext&&hi>=hnext){check((40320000n*d*b)**4n<1n<<BigInt(17*hnext),"lower tiling");check((1540n*d<<BigInt(hi+1))<=a,"upper tiling");let rec={k,lo,hi,from:hnext};if(first===null)first=rec;lastBand=rec;used++;minWidth=Math.min(minWidth,hi-lo+1);hnext=hi+1}if(hnext>=40000)break}
 check(hnext>=40000,"tiling coverage");
 let A=l3[0],B=l2[1],pm=0n,pn=1n,qm=1n,qn=0n,cf=[];
 while(B>0n){let k=A/B,p=k*pn+pm,q=k*qn+qm,dl=p*l2[0]-q*l3[1],du=p*l2[1]-q*l3[0],sign=dl>0n?1:du<0n?-1:0;if(!sign)break;cf.push({p,q,sign,delta:sign===1?dl:-du});[A,B]=[B,A-k*B];[pm,pn]=[pn,p];[qm,qn]=[qn,q];if(bit(q)>6600)break}
 let last=2n,denBands=0,ups=[];
 for(let i=0;i+1<cf.length;i++){let x=cf[i],y=cf[i+1];check(x.sign===-y.sign,"opposite signs");let u=x.sign===1?x:y,l=x.sign===-1?x:y;check(u.p*l.q-l.p*u.q===1n,"determinant");ups.push(u);if(x.q<2n||last>=2n**5120n)continue;check(x.q===last&&y.q>x.q,"denominator adjacency");check(x.q**17n>(2n*y.q)**4n&&x.delta**4n*x.q**17n>(2n*l2[1])**4n,"17/4 gap");last=y.q;denBands++}
 check(last>=2n**5120n,"denominator coverage");ups.sort((a,b)=>a.q<b.q?-1:a.q>b.q?1:0);
 const Q=24727,P=15601,N=32768;check(68n*10n**12n<3n*2n**68n,"drift");check(BigInt(Q)*l2[0]>BigInt(P)*l3[1],"rotation direction");
 const W=BigInt(Q)*(lb[1]+ceil(S,10n**12n)+BigInt(Q)*l2[1]-BigInt(P)*l3[0]),c=Number(W/l3[0]+1n);check(W<BigInt(c)*l3[0]&&c<Q,"width");
 function cap(q){let r=Array.from({length:q},(_,i)=>P*i%Q).sort((a,b)=>a-b),rr=r.concat(r.map(x=>x+Q));let j=0,m=0;for(let i=0;i<q;i++){while(j<i+q&&rr[j]-rr[i]<c)j++;m=Math.max(m,j-i)}return m}
 const caps=[Q,1054,485,84,19,8,3,2,1].map(q=>[q,cap(q)]);function greedy(s){let a=0;for(let [q,k] of caps){a+=Math.floor(s/q)*k;s%=q}return a}
 let maxExcess=0;for(let r=0;r<Q;r++)maxExcess=Math.max(maxExcess,Q*greedy(r)-c*r);let E=Math.ceil(maxExcess/Q);
 const aslope=4n*BigInt(N)*BigInt(Q)-21n*(BigInt(Q)+BigInt(N*c)),aintercept=21n*BigInt(N)*BigInt((20+E)*Q+c);
 check(aslope>0n&&aslope*BigInt(N)>aintercept,"amplitude tail");
 let j=0,prev=0,minSlack=1e9,finite=0,at71=null;
 for(let n=68;n<N;n++){let M=n<512?cap(n+1):Math.floor((c*(n+1)+Q*E)/Q);check(M>=prev,"monotone M");prev=M;const C=BigInt(6*(2*n+3))<<BigInt(M);while(j<ups.length&&ups[j].q<=C)j++;check(j<ups.length,"upper availability "+n);const F=ups[j].q;check(C<F&&C*F<=1n<<BigInt(n),"physical finite "+n);minSlack=Math.min(minSlack,n-bit(C*F)+1);finite++;if(n===71)at71={M,C:C.toString(),F:F.toString()}}
 check(2*269<6*100,"six slots");
 return {scope:"supplementary local exact arithmetic; not native",exponent:"17/4",cauchy:"73122192/9025",denBands,denLastBits:bit(last),tilingBands:used,first,lastBand,hnext,minWidth,tailSlope:slope.toString(),tailMargin:margin.toString(),amplitude:"369/100",ordinary:"369/50",c,caps,maxExcess,E,amplitudeTailSlope:aslope.toString(),amplitudeTailMargin:(aslope*BigInt(N)-aintercept).toString(),finiteHeights:finite,minSlack,at71}
}
console.log(JSON.stringify(audit(),null,2));
