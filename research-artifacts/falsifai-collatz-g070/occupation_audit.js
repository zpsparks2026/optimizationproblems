function auditOccupation(old){
 const ck=(x,s)=>{if(!x)throw Error(s)};
 const Q=24727,P=15601,c=4353,E=16,N=32768,scale=1n<<14000n;
 const ceil=(a,b)=>(a+b-1n)/b;
 function log(x,y){let A=BigInt(x-y),B=BigInt(x+y),p=A,q=B,L=0n,U=0n,j=1n;for(;;j+=2n){let num=2n*scale*p,den=j*q,l=num/den;if(l===0n)return [L,U+2n];L+=l;U+=ceil(num,den);p*=A*A;q*=B*B}}
 const l2=log(2,1),l32=log(3,2),l3=[l2[0]+l32[0],l2[1]+l32[1]];
 function cap(q){let v=Array.from({length:q},(_,i)=>P*i%Q).sort((a,b)=>a-b);let z=v.concat(v.map(x=>x+Q)),j=0,M=0;for(let i=0;i<q;i++){while(j<i+q&&z[j]-z[i]<c)j++;M=Math.max(M,j-i)}return M}
 function M(n){return n<512?cap(n+1):Math.floor((c*(n+1)+Q*E)/Q)}
 function C(n){return 12n*BigInt(2*n+3)*2n**BigInt(M(n))}
 // Prior certificate cannot simply be reused: doubling the count may invalidate C<F.
 let oldFails=0,oldProductFails=0;
 for(const row of old.rows){let f=BigInt(row.F),cc=12n*BigInt(2*row.hi+3)*2n**BigInt(row.M);if(cc>=f)oldFails++;if(cc*f>2n**BigInt(row.lo))oldProductFails++}
 ck(oldFails>0,"negative control");
 // Generate only the short CF prefix needed for the finite-height occupation bound.
 let X=l3[1],Y=l2[0],r0=0n,r1=1n,s0=1n,s1=0n,prev=null,upper=[];
 while(Y){let k=X/Y,p=k*r1+r0,q=k*s1+s0,dl=p*l2[0]-q*l3[1],du=p*l2[1]-q*l3[0],sign=dl>0n?1:du<0n?-1:0;if(!sign)break;let row={p,q,sign};if(prev){ck(prev.sign===-sign,"CF signs");let u=sign>0?row:prev,l=sign<0?row:prev;ck(u.p*l.q-l.p*u.q===1n,"determinant");if(!upper.length||upper[upper.length-1].F!==u.q)upper.push({E:u.p,F:u.q,A:l.p,D:l.q})}
 prev=row;[X,Y]=[Y,X-k*Y];[r0,r1]=[r1,p];[s0,s1]=[s1,q];if(upper.length&&upper[upper.length-1].F>C(N-1))break}
 let n=68,j=0,rows=[],minSlack=Infinity,minRatioBits=Infinity,prior=0n;
 for(let h=68;h<N;h++){let cc=C(h);ck(cc>=prior,"count monotonic "+h);prior=cc}
 while(n<N){let a=n,cc=C(a);while(j<upper.length&&upper[j].F<=cc)j++;ck(j<upper.length,"upper missing");let {A,D,E,F}=upper[j];ck(cc*F<=2n**BigInt(a),"finite floor "+n);
 let lo=a,hi=N-1;while(lo<hi){let mid=Math.floor((lo+hi+1)/2),v=C(mid);if(v<F&&v*F<=2n**BigInt(a))lo=mid;else hi=mid-1}let b=lo,v=C(b);
 ck(E*l2[0]-F*l3[1]>0n&&A*l2[1]-D*l3[0]<0n&&E*D-A*F===1n,"fresh signed Farey");
 ck(v<F&&v*F<=2n**BigInt(a),"band endpoints");
 minSlack=Math.min(minSlack,a-(v*F).toString(2).length+1);minRatioBits=Math.min(minRatioBits,F.toString(2).length-v.toString(2).length);
 rows.push({a,b,M:M(b),Cbits:v.toString(2).length,F:F.toString(),E:E.toString(),A:A.toString(),D:D.toString()});n=b+1}
 ck(n===N,"coverage");
 // S(n) < 2^((n+1)/4096) from t=2^-16, ln2>1/2, log(1+1/32768)<1/32768.
 ck((16n*16384n+100000n)*4096n<100000n*16384n,"sparse mask exponent");
 ck(32768<100000,"finite b=0");
 const B=BigInt(N)*BigInt(Q)*4096n;
 const slope=8n*B-45n*(B/BigInt(N)+BigInt(c)*B/BigInt(Q)+B/4096n);
 const inter=45n*(BigInt(21+E)*B+BigInt(c)*B/BigInt(Q)+B/4096n);
 ck(slope>0n&&slope*BigInt(N)>inter,"occupation tail");
 // Markov + periodic-tail coefficient for trajectory bound.
 ck(2n*100001n<400000n,"cycle good fraction");
 ck(2n*(100001n+800000n)<4000000n,"trajectory good fraction");
 // Deliberately stronger entropy allowance 1/512 destroys the tail slope.
 const badSlope=8n*B-45n*(B/BigInt(N)+BigInt(c)*B/BigInt(Q)+B/512n);
 ck(badSlope<=0n,"loose mask negative control");
 return {scope:"supplementary local arithmetic; not native execution",oldFails,oldProductFails,finiteBands:rows.length,minSlack,minRatioBits,countMonotonicChecks:N-68,tail:{den:B.toString(),slope:slope.toString(),intercept:inter.toString(),firstMargin:(slope*BigInt(N)-inter).toString(),badSlope:badSlope.toString()},rows}
}
const fs=require('fs');const old=JSON.parse(fs.readFileSync(process.argv[2]||'corrected_audit.json','utf8'));console.log(JSON.stringify(auditOccupation(old),null,2));
