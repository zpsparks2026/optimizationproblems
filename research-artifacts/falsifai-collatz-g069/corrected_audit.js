function audit(){
 const check=(x,msg)=>{if(!x)throw Error(msg)};
 const S=1n<<16384n, Q=24727,P=15601,N=32768;
 const ceil=(a,b)=>(a+b-1n)/b;
 function log(a,b){a=BigInt(a);b=BigInt(b);const p=a-b,q=a+b, zl=S*p*p/(q*q),zu=ceil(S*p*p,q*q);let lo=S*p/q,hi=ceil(S*p,q),L=0n,U=0n,j=1n;for(;j<100000n;j+=2n){if(hi<=2n)return [L,U+4n];L+=2n*lo/j;U+=ceil(2n*hi,j);lo=lo*zl/S;hi=ceil(hi*zu,S)}throw Error("tail")}
 const l2=log(2,1),l3=log(3,1),lb=log(91,75);
 check(2*66<6*25,"physical six-slot bound");check(!(2*66<5*25),"five-slot mutant");
 check(180000n**5n*9n**23n<125n**23n,"analytic rate");
 check(40n*(30n+18n)+8n*17n*23n<5120n,"analytic cutoff"); // 40*(48+17*23/5) = 5048
 check(68n*10n**12n<3n*2n**68n,"drift");
 check(BigInt(Q)*l2[0]>BigInt(P)*l3[1],"rotation direction");
 const W=BigInt(Q)*(lb[1]+ceil(S,10n**12n)+BigInt(Q)*l2[1]-BigInt(P)*l3[0]);const c=Number(W/l3[0]+1n);
 check(c<Q && c>0,"width");check(W<BigInt(c)*l3[0],"width bound");
 let A=l3[0],B=l2[1],pm=0n,pn=1n,qm=1n,qn=0n;let cf=[];
 while(B>0n){let k=A/B,p=k*pn+pm,q=k*qn+qm,dl=p*l2[0]-q*l3[1],du=p*l2[1]-q*l3[0];let sign=dl>0n?1:du<0n?-1:0;if(!sign)break;cf.push({p,q,sign,delta:sign===1?dl:-du});[A,B]=[B,A-k*B];[pm,pn]=[pn,p];[qm,qn]=[qn,q];if(q.toString(2).length>6200)break;}
 let last=2n,denBands=0;
 for(let i=0;i+1<cf.length;i++){let {p,q,sign,delta}=cf[i],{p:p2,q:q2,sign:s2}=cf[i+1];if(q<2n)continue;if(last>=2n**5120n)break;check(q===last&&q2>q&&sign===-s2&&(p*q2-p2*q===1n||p*q2-p2*q===-1n),"CF adjacent");check(q**37n>(2n*q2)**8n && delta**8n*q**37n>(2n*l2[1])**8n,"37/8 gap "+q);last=q2;denBands++}
 check(last>=2n**5120n,"CF coverage");
 function cap(q){let d=new Int32Array(Q+1);function add(a,b){d[a]++;d[b+1]--}for(let i=0;i<q;i++){let r=P*i%Q,lo=r-c+1;if(lo<0){add(0,r);add(lo+Q,Q-1)}else add(lo,r)}let m=0,s=0;for(let i=0;i<Q;i++){s+=d[i];m=Math.max(m,s)}return m}
 const sizes=[Q,1054,485,84,19,8,3,2,1],caps=sizes.map(q=>[q,cap(q)]);
 function greedy(s){let a=0;for(let [q,k] of caps){a+=Math.floor(s/q)*k;s%=q}return a}
 let maxExcess=0;for(let r=0;r<Q;r++)maxExcess=Math.max(maxExcess,Q*greedy(r)-c*r);let E=Math.ceil(maxExcess/Q);
 const slope=8n*BigInt(N)*BigInt(Q)-45n*(BigInt(Q)+BigInt(N*c)),intercept=45n*BigInt(N)*BigInt((20+E)*Q+c);
 check(slope>0n&&slope*BigInt(N)>intercept,"tail slope");
 // for n>=N=2^15: 6(2n+3)<=32(n+1) <= 2^(20+floor(n/N)).
 let ups=[];for(let i=0;i+1<cf.length;i++){let x=cf[i],y=cf[i+1];if(x.sign===y.sign)continue;let u=x.sign===1?x:y,l=x.sign===-1?x:y;check(u.p*l.q-l.p*u.q===1n,"finite determinant");ups.push(u)}ups.sort((a,b)=>a.q<b.q?-1:a.q>b.q?1:0);
 let j=0,fail=[],maxN=0,minSlack=999999,exact=0,band=0,rows=[];let n=68;
 while(n<N){let M=n<512?cap(n+1):Math.floor((c*(n+1)+Q*E)/Q); // floor of exact upper bound
 let C=BigInt(6*(2*n+3))<<BigInt(M);while(j<ups.length&&ups[j].q<=C)j++;if(j>=ups.length){fail.push({n,why:"no upper"});break}let F=ups[j].q;if(F*C>2n**BigInt(n)){fail.push({n,M,Cbits:C.toString(2).length,Fbits:F.toString(2).length});n++;continue}
 let lo=n,hi=n;
 // uniform cap monotone; use same F for maximal band by testing right endpoint
 let l=n+1,r=N-1;while(l<=r){let m=(l+r)>>1;let mm=m<512?cap(m+1):Math.floor((c*(m+1)+Q*E)/Q);let cc=BigInt(6*(2*m+3))<<BigInt(mm);if(cc<F&&F*cc<=2n**BigInt(lo)){hi=m;l=m+1}else r=m-1}
 // At transition from exact to envelope bound is monotone; explicit check at hi.
 let mm=hi<512?cap(hi+1):Math.floor((c*(hi+1)+Q*E)/Q),cc=BigInt(6*(2*hi+3))<<BigInt(mm);
 check(cc<F&&F*cc<=2n**BigInt(lo),"band bound");rows.push({lo,hi,M:mm,F:F.toString(),Cbits:cc.toString(2).length});minSlack=Math.min(minSlack,lo-(F*cc).toString(2).length+1);band++;n=hi+1;}
 check(!fail.length&&n===N,"finite coverage "+JSON.stringify(fail.slice(0,5)));
 return {scaleBits:16384,endpoint:"91/25",separationExponent:"37/8",cfCount:cf.length,denBands,denLastBits:last.toString(2).length,c,caps,maxExcess,E,tailN:N,slope:slope.toString(),intercept:intercept.toString(),finiteBands:band,minSlack,rows,negativeControls:{rateFailsBelow:180000n**3n*9n**13n>=125n**13n,cutoffFailsAt4096:40n*(30n+18n)+8n*17n*23n>=4096n},scope:"local exact arithmetic, not native execution",physicalSlots:6}
}
console.log(JSON.stringify(audit(),null,2))
