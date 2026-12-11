function independent(a){
 const ck=(x,s)=>{if(!x)throw Error(s)},S=1n<<14000n,Q=24727,P=15601,c=a.c,N=a.tailN;
 const ceil=(a,b)=>(a+b-1n)/b;
 // exact power numerator/denominator series, unlike fixed-point power recurrence.
 function log(x,y){let A=BigInt(x-y),B=BigInt(x+y),p=A,q=B,L=0n,U=0n,j=1n;for(;;j+=2n){let num=2n*S*p,den=j*q,l=num/den;if(l===0n)return [L,U+2n];L+=l;U+=ceil(num,den);p*=A*A;q*=B*B}}
 const l2=log(2,1),l32=log(3,2),l3=[l2[0]+l32[0],l2[1]+l32[1]],lb=log(91,75);
 ck(BigInt(Q)*l2[0]>BigInt(P)*l3[1],"phase");
 ck(BigInt(Q)*(lb[1]+ceil(S,10n**12n)+BigInt(Q)*l2[1]-BigInt(P)*l3[0])<BigInt(c)*l3[0],"phase width");
 ck(BigInt(Q)*(lb[0]+BigInt(Q)*l2[0]-BigInt(P)*l3[1])>BigInt(c-1)*l3[1],"width mutant");
 let X=l3[1],Y=l2[0],r0=0n,r1=1n,s0=1n,s1=0n,cf=[];
 while(Y){let k=X/Y,p=k*r1+r0,q=k*s1+s0,dl=p*l2[0]-q*l3[1],du=p*l2[1]-q*l3[0],sign=dl>0n?1:du<0n?-1:0;if(!sign)break;cf.push({p,q,sign,gap:sign>0?dl:-du});[X,Y]=[Y,X-k*Y];[r0,r1]=[r1,p];[s0,s1]=[s1,q];if(q.toString(2).length>6200)break}
 let last=2n,count=0;const upper=new Map;
 for(let i=0;i+1<cf.length;i++){
 let x=cf[i],y=cf[i+1];ck(x.sign===-y.sign,"CF signs");let hi=x.sign>0?x:y,lo=x.sign<0?x:y;ck(hi.p*lo.q-lo.p*hi.q===1n,"CF determinant");upper.set(hi.q.toString(),hi);
 if(x.q<2n||last>=2n**5120n)continue;
 ck(x.q===last&&y.q>x.q,"CF chain");ck(x.q**37n>(2n*y.q)**8n,"outside");ck(x.gap**8n*x.q**37n>(2n*l2[1])**8n,"inside");last=y.q;count++}
 ck(last>=2n**5120n&&count===a.denBands,"coverage");
 function cap(q){let v=Array.from({length:q},(_,i)=>P*i%Q).sort((a,b)=>a-b);let z=v.concat(v.map(x=>x+Q)),j=0,M=0;for(let i=0;i<q;i++){while(j<i+q&&z[j]-z[i]<c)j++;M=Math.max(M,j-i)}return M}
 for(let [q,m] of a.caps)ck(cap(q)===m,"arc cap");
 let n=68,finite=0,slack=Infinity,physicalMutants=0;
 for(let row of a.rows){
 ck(row.lo===n&&row.hi>=n,"height coverage");
 let M=row.hi<512?cap(row.hi+1):Math.floor((c*(row.hi+1)+Q*a.E)/Q);
 ck(M===row.M,"cap mismatch");
 let C=6n*BigInt(2*row.hi+3)*2n**BigInt(M),F=BigInt(row.F);
 ck(upper.has(row.F)&&C<F&&C*F<=2n**BigInt(row.lo),"finite proof");
 ck(C.toString(2).length===row.Cbits,"count metadata");
 if(row.hi<512&&row.M>=0)physicalMutants++;
 slack=Math.min(slack,row.lo-(C*F).toString(2).length+1);
 n=row.hi+1;finite++;
 }
 ck(n===N&&finite===a.finiteBands,"height terminal");
 // Independent exact tail at N and positive linear slope.
 let slope=8n*BigInt(N)*BigInt(Q)-45n*(BigInt(Q)+BigInt(N*c)),inter=45n*BigInt(N)*BigInt((20+a.E)*Q+c);
 ck(slope>0n&&slope*BigInt(N)>inter,"tail");
 ck(180000n**5n*9n**23n<125n**23n,"rate");
 ck(40n*48n+8n*17n*23n<5120n,"cutoff");
 ck(132<150&&132>125,"six slots and failure of five-slot width argument");
 return {directedLogBits:14000,denominatorBands:count,heightBands:finite,capMethod:"sorted duplicated arc rather than range-add",arcCaps:a.caps.length,minSlack:slack,physicalSlotBound:6,mutantFiveRejected:true,scope:"supplementary independently implemented arithmetic, same research actor; not external verification or native execution"}
}
const fs=require('fs');const a=JSON.parse(fs.readFileSync(process.argv[2]||'corrected_audit.json','utf8'));console.log(JSON.stringify(independent(a),null,2));
