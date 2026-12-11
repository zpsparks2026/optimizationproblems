function independentOccupation(){
 const check=(x,s)=>{if(!x)throw Error(s)};
 const Q=24727,P=15601,c=4353,N=32768,sc=1n<<16384n;
 const ceil=(a,b)=>(a+b-1n)/b;
 function logs(a,b){a=BigInt(a);b=BigInt(b);const p=a-b,q=a+b, zl=sc*p*p/(q*q),zu=ceil(sc*p*p,q*q);let lo=sc*p/q,hi=ceil(sc*p,q),L=0n,U=0n;for(let j=1n;j<100000n;j+=2n){if(hi<=2n)return [L,U+4n];L+=2n*lo/j;U+=ceil(2n*hi,j);lo=lo*zl/sc;hi=ceil(hi*zu,sc)}throw Error("log tail")}
 let l2=logs(2,1),l3=logs(3,1);
 function cap(q){let d=new Int32Array(Q+1);function add(a,b){d[a]++;d[b+1]--}for(let i=0;i<q;i++){let r=P*i%Q,lo=r-c+1;if(lo<0){add(0,r);add(lo+Q,Q-1)}else add(lo,r)}let m=0,s=0;for(let i=0;i<Q;i++){s+=d[i];m=Math.max(m,s)}return m}
 let caps=[Q,1054,485,84,19,8,3,2,1].map(q=>[q,cap(q)]);
 function greedy(r){let x=0;for(let [q,v] of caps){x+=Math.floor(r/q)*v;r%=q}return x}
 let max=0;for(let i=0;i<Q;i++)max=Math.max(max,Q*greedy(i)-c*i);check(max===390363,"remainder envelope");
 function C(n){let m=n<512?cap(n+1):Math.floor((c*(n+1)+Q*16)/Q);return BigInt(12*(2*n+3))<<BigInt(m)}
 let x=l3[0],y=l2[1],p0=0n,p1=1n,q0=1n,q1=0n,previous=null,ups=[];
 while(y){let k=x/y,p=k*p1+p0,q=k*q1+q0,s=p*l2[0]>q*l3[1]?1:p*l2[1]<q*l3[0]?-1:0;check(s!==0,"needed CF not resolved");if(previous){check(s!==previous.s,"sign");let u=s>0?{p,q}:previous,l=s<0?{p,q}:previous;check(u.p*l.q-l.p*u.q===1n,"adjacent");if(!ups.length||u.q!==ups[ups.length-1])ups.push(u.q)}previous={p,q,s};[x,y]=[y,x-k*y];[p0,p1]=[p1,p];[q0,q1]=[q1,q];if(ups.length&&ups[ups.length-1]>C(N-1))break}
 let j=0,minSlack=Infinity,changes=0;for(let n=68;n<N;n++){let cc=C(n);while(ups[j]<=cc){j++;changes++}check(j<ups.length,"upper exists");let F=ups[j];check(cc<F&&cc*F<=2n**BigInt(n),"point coverage "+n);minSlack=Math.min(minSlack,n-(cc*F).toString(2).length+1)}
 // Exact sparse generating-function test at the integer boundary and several large n.
 let sparse=[];
 for(let n of [68,32767,32768,99998,99999,100000,199999,999999,9999999]){let m=BigInt(n+1),b=Math.floor((n+1)/100000),a=1n,z=1n;for(let j=1;j<=b;j++){a=a*(m-BigInt(j-1))*2n/BigInt(j);z+=a}
 check(z**4096n<2n**m,"direct sparse sum "+n);sparse.push({n,b,bits:z.toString(2).length})}
 // Generic deterministic walk decomposition/Markov identity controls (not Collatz frontier).
 let traces=0,cyclic=0,maskTests=0;
 for(let size=1;size<=4;size++){for(let k=0;k<size**size;k++){let f=[],z=k;for(let i=0;i<size;i++){f.push(z%size);z=Math.floor(z/size)}for(let start=0;start<size;start++){let a=[],u=start;for(let i=0;i<12;i++){a.push(u);u=f[u]}let p=0,L=0,seen=new Map;for(let i=0;i<a.length;i++){if(seen.has(a[i])){p=seen.get(a[i]);L=i-p;break}seen.set(a[i],i)}
 for(let mask=0;mask<2**size;mask++){let high=v=>(mask>>v)&1,H=a.reduce((s,v)=>s+high(v),0);for(let n=1;n<=4;n++){let good=0,bad=0,highstarts=0;for(let i=0;i<12-n;i++){let w=a.slice(i,i+n+1).reduce((s,v)=>s+high(v),0);if(w>1)bad++;if(high(a[i]))highstarts++;if(w<=1&&!high(a[i]))good++}check(2*bad<=(n+1)*H,"Markov");check(good>=12-n-bad-highstarts,"good count");maskTests++}
 if(L){let h=a.slice(p,p+L).reduce((s,v)=>s+high(v),0);if(h*4>=L){check(12-p<=8*H,"period tail");cyclic++}}
 traces++}}}}
 // Exact tail with factor 2 and sparse-mask overhead, evaluated independently.
 let D=32768n*24727n*4096n,margin=n=>8n*D*n-45n*(37n*D+D*n/32768n+4353n*(n+1n)*D/24727n+(n+1n)*D/4096n);
 let m=margin(32768n),s=margin(32769n)-m;check(m===1596380468117504n&&s===218155307008n,"tail");
 return {scope:"same-actor independent local implementation; not native",pointHeightChecks:N-68,pointMinSlack:minSlack,upperIndexChanges:changes,remainderChecks:Q,maskTests,traces,cyclic,sparse,tailMargin:m.toString(),tailSlope:s.toString()}
}
console.log(JSON.stringify(independentOccupation(),null,2));
